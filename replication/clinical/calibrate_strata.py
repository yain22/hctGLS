"""Bounded-gap calibration of the thresholded REML rule in each trial-design sensitivity."""
import csv
import tempfile
from pathlib import Path
from calibrate_cgm import calibrate_row


def main():
    folder = Path(__file__).resolve().parent / "results"
    with (folder / "stratified_gls.csv").open(newline="") as stream:
        records = list(csv.DictReader(stream))
    with tempfile.TemporaryDirectory() as temp:
        for row in records:
            r, b = float(row["critical_r_upper"]), float(row["critical_b_upper"])
            calibration = calibrate_row(("design_REML_95", r, [b], temp))[0]
            critical = calibration["critical_value"]
            est, se = float(row["thresholded"]), float(row["sigma0"])
            row.update(threshold_lo=est-critical*se, threshold_hi=est+critical*se, critical=critical)
    with (folder / "stratified_intervals.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, records[0].keys())
        writer.writeheader()
        writer.writerows(records)


if __name__ == "__main__":
    main()
