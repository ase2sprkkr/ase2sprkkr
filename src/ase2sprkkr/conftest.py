import pytest

# pytest sorting stuff to run the fast tests first

def pytest_collection_modifyitems(items):
    items.sort(
        key=lambda item: item.get_closest_marker("slow") is not None
    )

def pytest_configure(config):
    config.addinivalue_line(
        "markers",
        "slow: marks tests as slow",
    )
    config.addinivalue_line(
        "markers",
        "smoke: representative, self-contained smoke test",
    )


@pytest.fixture
def without_pyparsing_memoization():
    # matplotlib enables global packrat caching, whose lock serializes parse actions.
    # Exercise overlapping independent grammars without changing other tests.
    import pyparsing as pp
    with pp.testing.reset_pyparsing_context():
        pp.ParserElement.disable_memoization()
        yield
