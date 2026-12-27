"""Rebuild the numerical evidence offline in a temporary directory."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run,check_output
from random import Random
import runpy


def main():
    here=Path(__file__).resolve().parent
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/"calibrate"
        run(["c++","-std=c++17","-O3","-ffp-contract=off",str(here/"calibrate.cpp"),
             "-o",str(exe)],check=True)
        for name,cmd in [("checks.txt",["python3","-IBS",str(here/"verify.py"),str(exe)]),
                         ("simulation.csv",[str(exe)])]:
            result=check_output(cmd)
            expected=(here/name).read_bytes()
            if result!=expected:
                import difflib
                print(''.join(difflib.unified_diff(expected.decode().splitlines(True),
                                                   result.decode().splitlines(True)))[:3000])
                raise SystemExit("Output mismatch in "+name)
            print(name,"reproduced")
        # The new designs take exact-model masses converted to binary64.
        expanded=Path(tmp)/"matching"
        run(["c++","-std=c++17","-O3","-ffp-contract=off",str(here/"matching.cpp"),
             "-o",str(expanded)],check=True)
        feed=check_output(["python3","-IBS",str(here/"population.py")])
        for name,cmd,inp in [
                ("matching.csv",[str(expanded)],feed),
                ("archives.txt",["python3","-IBS",str(here/"archives.py")],b"")]:
            actual=check_output(cmd,input=inp)
            expected=(here/name).read_bytes()
            if expected!=actual:
                import difflib
                print(''.join(difflib.unified_diff(expected.decode().splitlines(True),
                                                   actual.decode().splitlines(True)))[:3000])
                raise SystemExit("Output mismatch in "+name)
            print(name,"reproduced",flush=True)
    tabulate=runpy.run_path(str(here/'archive_table.py'))['tabulate']
    assert tabulate()==(here/'archive_rows.tex').read_text()
    print('Table 2 strata, probabilities and rejection percentages reproduced.')
    points = runpy.run_path(str(here/'figure.py'))['points']()
    assert points == (here/'coordinates.tex').read_text()
    rows = runpy.run_path(str(here/'table.py'))['rows']()
    table = (here/'table.tex').read_text()
    assert rows == table.split('\\midrule\n')[1].split('\\bottomrule')[0]
    print("Figure 1 coordinates and Table 1 entries reproduced.")
    test=runpy.run_path(str(here/'audit.py'))['test']
    for row in ([[3,1],[4,3],[5,2]],[[10,2],[11,7]],[[7,0],[8,0]],[[22,4]]):
        exact=test(row,enumerate_all=True)
        mc=test(row,9999,Random(73521))
        assert max(float(abs(x-y)) for x,y in zip(exact,mc))<.03
    print("Integer sampler agrees with four exact-enumeration checks within 0.03.")


if __name__=='__main__':
    main()
