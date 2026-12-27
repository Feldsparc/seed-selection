"""Fast checks of the archived tables, simulation counts and sampling calculations."""
import ast
import csv
from fractions import Fraction
from math import comb, isclose
from pathlib import Path


DATA = Path(__file__).resolve().parent / "replication"


def csv_rows(name):
    with (DATA / name).open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


def simulation():
    counts = csv_rows("simulation.csv")
    assert [int(r["id"]) for r in counts] == list(range(1, 40))
    for row in counts:
        assert int(row["reps"]) == 1600
        for test in ("cross", "trend", "combined", "known", "moment", "matched"):
            assert 0 <= int(row[test]) <= 1600
    assert counts[28]["budget"] == "varying" and int(counts[28]["trend"]) == 1374
    matches = csv_rows("matching.csv")
    assert [int(r["id"]) for r in matches] == [1, 2, 3]
    assert all(int(r["repeats"]) == 10000 and int(r["draws"]) == 999 for r in matches)
    retry = matches[1]
    assert [int(retry[k]) for k in ("n", "cross", "trend", "both")] == [13386, 2591, 7268, 6251]
    print("39 simulation designs and 3 matching designs. Rejection rates in the retry design")
    for name in ("cross", "trend", "both"):
        print(f"  {name:6s} {int(retry[name]) / int(retry['repeats']):.2%}")


def first_records():
    text = (DATA / "archives.txt").read_text(encoding="utf-8")
    lines = text.splitlines()
    cases = [row for row in lines if row.startswith("d ")]
    assert len(cases) == 2
    for label, row, n, expected in zip(("0", "0.4"), cases, [12171, 13386], [0.2182280688, 0.2834212775]):
        assert row.startswith(f"d {label} cells ")
        cells = ast.literal_eval(row.split(" cells ")[1])
        assert len(cells) == 7 and all(0 <= fail <= size for size, fail in cells)
        assert sum(size for size, fail in cells) == n
        i = lines.index(row)
        assert int(lines[i+1].split()[-1]) == 5*n
        p, q, both = [float(r.split()[1]) for r in lines[i+2:i+5]]
        assert abs(min(1, 2*min(p, q)) - both) < 2e-10 and both == expected

    # Sample without replacement from one fixed archive.
    size, first, final = 13386, 9135, 6534
    assert f"2601 {size} {first} {final} 50287" in text
    conversions = first - final

    def detection(m):
        return 1 - Fraction(comb(size-conversions, m), comb(size, m))

    assert detection(13) < Fraction(19, 20) <= detection(14)
    assert isclose(float(detection(14)), 0.9515093460446507, abs_tol=1e-14, rel_tol=0)

    # New independent draws from each of two different populations.
    for key, minimum in [("visible conversion probability in population ", 14), ("geometric mean hit ", 170)]:
        p = Fraction(text.split(key)[1].split()[0])
        assert (1-p)**minimum <= Fraction(1, 20) < (1-p)**(minimum-1)
    print(f"Detection in 14 fixed-archive draws: {float(detection(14)):.6f}.")
    print("First sample sizes reaching 95% for new records: 14 and 170 across two designs.")


def main():
    if not __debug__:
        raise SystemExit("Checks require assertions enabled.")
    simulation()
    first_records()
    for name in ("coordinates.tex", "archive_rows.tex", "table.tex"):
        assert (DATA / name).read_bytes() == (DATA / "paper" / name).read_bytes(), name
    print("All three TeX inputs agree with the paper.")


if __name__ == "__main__":
    main()
