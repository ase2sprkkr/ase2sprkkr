import asyncio
import warnings

import pytest

from ..backward_compatibility import ExceptionGroup, _FallbackExceptionGroup
from ..process_output_reader import AsyncioFileReader
from ..warnings import (
    DataValidityError,
    DataValidityErrors,
    DataValidityWarning,
    ValidationResult,
    catch_warnings_of,
)


class TestCommon:
    @pytest.mark.parametrize("collect", (False, True))
    def test_validation_collection_does_not_capture_other_warnings(self, collect):
        validation = DataValidityWarning("validation")
        error = DataValidityError("error")
        assert isinstance(validation, ValidationResult) and isinstance(error, ValidationResult)
        if not collect:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                ValidationResult.emit([validation, error])
            assert [validation, error] == [item.message for item in caught]
            with pytest.raises(TypeError):
                ValidationResult.emit(UserWarning("not a validation result"))

        def emit():
            ValidationResult.emit(validation)
            warnings.warn("ordinary", UserWarning)
            if collect:
                raise error

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            if collect:
                selected = ValidationResult.collect(emit)
            else:
                with catch_warnings_of(ValidationResult) as selected:
                    emit()
        assert selected == ([validation, error] if collect else [validation])
        assert ["ordinary"] == [str(item.message) for item in caught]

    def test_validation_reporting_warns_before_raising_errors(self):
        first = DataValidityError("first")
        later = DataValidityWarning("later")
        second = DataValidityError("second")

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            with pytest.raises(DataValidityErrors) as raised:
                ValidationResult.report([first, later, second], "raise")

        assert isinstance(raised.value, DataValidityError)
        assert isinstance(raised.value, ExceptionGroup)
        assert (first, second) == raised.value.exceptions
        assert isinstance(raised.value.derive((first,)), DataValidityErrors)
        assert [later] == [item.message for item in caught]

        with pytest.raises(DataValidityError) as raised:
            ValidationResult.report([first], "raise")
        assert raised.value is first

    @pytest.mark.parametrize("as_strings", (False, True))
    def test_diagnostic_paths(self, as_strings):
        paths = (("ENERGY", "EMINEV"), ("ENERGY", "EMAXEV"))
        supplied = tuple(".".join(path) for path in paths) if as_strings else paths
        issue = DataValidityWarning("paired", paths=supplied)
        default = DataValidityError("default")
        single = DataValidityError("single", path=supplied[0])
        assert ValidationResult.collect(
            ValidationResult.emit, [issue, default, single], path=lambda: "TASK.NE"
        ) == [issue, default, single]
        assert issue.paths == paths
        assert default.paths == (("TASK", "NE"),)
        assert single.paths == (paths[0],)
        assert DataValidityError("indexed", path=("ENERGY", "NE", 1)).paths == (("ENERGY", "NE", 1),)
        with pytest.raises(TypeError):
            DataValidityError("ambiguous", path=supplied[0], paths=supplied)

    def test_fallback_exception_group_can_split_nested_groups(self):
        first = ValueError("first")
        second = TypeError("second")
        nested = _FallbackExceptionGroup("nested", (second,))
        group = _FallbackExceptionGroup("all", (first, nested))

        selected = group.subgroup(ValueError)
        assert selected.exceptions == (first,)

        selected, remainder = group.split(TypeError)
        assert selected.exceptions[0].exceptions == (second,)
        assert remainder.exceptions == (first,)

    @pytest.mark.parametrize("borrowed", (False, True))
    def test_asyncio_file_reader(self, tmp_path, borrowed):
        async def check(reader):
            assert await reader.readline() == b"First line\n"
            assert await reader.readline() == b"Second line\n"
            assert await reader.readuntil(b"is") == b"Hi, this"
            assert await reader.readuntil(b"is") == b" is"
            assert await reader.readuntil(b"!!!") == b" a very long file!! really!!!"
            assert await reader.readuntil(b"123456") == b" 12345123456"
            with pytest.raises(asyncio.IncompleteReadError):
                await reader.readuntil(b"123456")

        from contextlib import nullcontext
        source = tmp_path / "output"
        source.write_bytes(b"First line\nSecond line\nHi, this is a very long file!! really!!! 12345123456789")
        with (source.open("rb") if borrowed else nullcontext(source)) as file:
            with AsyncioFileReader(file, buffersize=5) as reader:
                stream = reader.file
                assert not stream.closed
                asyncio.run(check(reader))
            assert stream.closed is not borrowed

    @pytest.mark.parametrize("custom,wrapped", [(False, False), (True, False), (False, True)])
    def test_cached_property(self, custom, wrapped):
        from ..decorators import cached_property

        def modifier(function):
            def wrap(self):
                return function(self)
            return cached_property(wrap)

        decorate = modifier if wrapped else cached_property

        class A:
            u = 1

            @decorate
            def a(self):
                self.__class__.u += 1
                return self.__class__.u

            @decorate
            def b(self):
                self.__class__.u += 1
                return self.__class__.u

            if custom:
                @a.setter
                def a(self, value):
                    self.__dict__["a"] = value + 10

                @a.deleter
                def a(self):
                    self.__dict__["a"] = 25

        a = A()
        assert a.a == a.a == 2
        assert a.b == a.b == 3
        assert a.a == 2
        a.a = 5
        assert a.a == a.a == (15 if custom else 5)
        del a.a
        assert a.a == a.a == (25 if custom else 4)
        other = A()
        assert other.a == other.a == (4 if custom else 5)
        assert a.b == 3
