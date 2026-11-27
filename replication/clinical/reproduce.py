"""Reproduce the hybrid-trial analysis from the two Jaeb data archives."""

import argparse
from pathlib import Path
import subprocess
import sys
import tempfile


CLINICAL = Path(__file__).resolve().parent
REPLICATION = CLINICAL.parent

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trial_archive", type=Path, help="JDRF trial ZIP, dataset 563")
    parser.add_argument("registry_archive", type=Path, help="T1D Exchange longitudinal ZIP, dataset 536")
    args = parser.parse_args()
    trial = args.trial_archive.resolve(strict=True)
    registry = args.registry_archive.resolve(strict=True)

    with tempfile.TemporaryDirectory(prefix="cgm-") as temporary:
        cache = Path(temporary) / "cohorts.rds"
        subprocess.run(
            ["Rscript", CLINICAL / "cohort" / "build_cache.R", str(trial), str(registry), str(cache)],
            cwd=REPLICATION, check=True,
        )
        for script in ("fit_cgm.R", "selection_sensitivity.R", "stratified_trial.R", "subsample_registry.R"):
            print(f"Running {script}", flush=True)
            subprocess.run(["Rscript", CLINICAL / script, str(cache)], cwd=REPLICATION, check=True)

    for script in ("calibrate_cgm.py", "calibrate_strata.py", "check_calibration.py"):
        print(f"Running {script}", flush=True)
        subprocess.run([sys.executable, CLINICAL / script], cwd=REPLICATION, check=True)
    subprocess.run(["Rscript", CLINICAL / "plot_borrowing.R"], cwd=REPLICATION, check=True)


if __name__ == "__main__":
    main()
