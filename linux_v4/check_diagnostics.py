"""Compare the downloaded Linux time histories with the first 120 ns of V4."""
import argparse
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REFERENCE = HERE.parent / "v4/runs/hill112/diags/reducedfiles"
# field, interval in steps, column, absolute tolerance, relative tolerance
CHECKS = {
    "macro_count": ("count", 1, 2, 0., 0.),
    "proton_weight": ("count", 1, 5, 0., 1.e-10),
    "proton_energy_J": ("energy", 20, 3, 0., 1.e-7),
    "E_max_V_per_m": ("extrema", 1, 5, 1.e-5, 1.e-6),
    "B_max_T": ("extrema", 1, 9, 1.e-8, 1.e-6),
}


def series(folder, name, interval, column, reference):
    data = np.loadtxt(folder / (name + ".txt"))
    steps = np.arange(0, 121, interval)
    if reference:
        data = data[:len(steps)]
    np.testing.assert_array_equal(data[:, 0], steps)
    np.testing.assert_allclose(data[:, 1], steps * 1.e-9, rtol=0., atol=1.e-16)
    return data[:, column]


def compare(folder):
    for key, (name, interval, column, atol, rtol) in CHECKS.items():
        expected = series(REFERENCE, name, interval, column, True)
        observed = series(folder, name, interval, column, False)
        delta = np.abs(observed - expected)
        yield dict(quantity=key, samples=len(expected), max_abs_difference=delta.max(),
                   step_at_max_difference=int(delta.argmax()) * interval, final_linux=observed[-1],
                   final_v4=expected[-1], atol=atol, rtol=rtol,
                   passed=bool(np.allclose(observed, expected, rtol=rtol, atol=atol)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="contains count.txt, energy.txt and extrema.txt")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    records = list(compare(args.folder))
    with args.out.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    if not all(r["passed"] for r in records):
        raise SystemExit("Check differences in " + str(args.out))
