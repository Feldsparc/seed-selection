"""Reproduce the body of Table 1 by row ID."""
import csv
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path


def rows():
    with Path(__file__).with_name("simulation.csv").open(newline="") as source:
        data = {int(row["id"]): row for row in csv.DictReader(source)}
    labels = {("null", "5"): "One", ("geometric", "5"): "Geometric, cap five",
              ("fixed", "5"): "One or five", ("fixed", "20"): "One or twenty"}
    results = []
    for i in [2, 3, 4, 7, 12, 13, 14, 17, 15, 16, 18]:
        x = data[i]
        assert (x["baseline"], x["R"], x["reps"]) == ("wide", "5", "1600")
        cells = [x["n"], labels[x["budget"], x["M"]], x["d"].replace("0.", "."), x["lambda"]]
        for key in ["cross", "trend", "matched", "known"]:
            value = 100 * Decimal(x[key]) / Decimal(x["reps"])
            cells.append(str(value.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)))
        results.append(" & ".join(cells) + r"\\")
    return "\n".join(results) + "\n"


if __name__ == "__main__":
    print(rows(), end="")
