"""Example of an ARPES calculation and plotting its results."""


def main():

    import numpy as np
    from ase.atoms import Atoms
    from ase2sprkkr import SPRKKR

    a = Atoms(symbols="H", cell=np.array([(1.0, 0, 0), (0, 1, 0), (0, 0, 1)]))
    a.pbc = True
    xx = SPRKKR(atoms=a)
    out = xx.calculate(options={"NITER": 2})
    calc = out.calculator

    # running ARPES TASK
    calc.change_task("arpes")
    calc.set("NE", 10)
    calc.set("NKTAB", 30)
    calc.set("NKTAB2D", 30)
    calc.set("NKTAB3D", 30)
    out = out.calculator.calculate()
    print(out.spectrum.ENERGY())
    # plotting
    out.spectrum.plot()
    out.spectrum.TOTAL.plot(filename="out.png")

    # Direct reading of earlier calculated result files
    from ase2sprkkr import ResultFile

    of2 = ResultFile.from_file("H_ARPES_ARPES_data.spc")
    of2.ENERGY()

    # One can do calculations with SPC files
    print((out.spectrum).ENERGY())
    print((of2 + out.spectrum).ENERGY())
    print((of2 - out.spectrum).TOTAL())
    (of2 - out.spectrum).plot()


if __name__ == "__main__":
    main()
