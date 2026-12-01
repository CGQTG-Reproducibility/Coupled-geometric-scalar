#!/usr/bin/env python3
"""Check historical numerical archive data; does not replay the solver."""
import argparse
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent

def read_csv(path):
    if not path.is_file():
        raise FileNotFoundError(f"Required source data missing: {path}. See README.md")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))

def check():
    first = ROOT / "historical" / "first_round"
    alpha = ROOT / "historical" / "alpha_sweep"
    campaigns = [
        ("first_round", [first / n for n in
         ("F1_search.csv", "F2_search.csv", "F1_extended.csv", "F2_extended.csv")], 1169, 315),
        ("alpha_sweep", sorted(alpha.glob("F?_alpha_*_search.csv")), 4012, 1177),
    ]
    for name, files, expected, expected_complete in campaigns:
        if name == "alpha_sweep" and len(files) != 20:
            raise RuntimeError(f"Missing alpha-sweep CSV files: expected 20, got {len(files)}")
        n = complete = 0
        for path in files:
            records = read_csv(path)
            n += len(records)
            complete += sum(record.get("status") == "COMPLETE_60" for record in records)
        if (n, complete) != (expected, expected_complete):
            raise AssertionError(f"{name}: observed {(n, complete)}; expected {(expected, expected_complete)}")
        print(f"PASS {name}: {n} records, {complete} COMPLETE_60")
    winners = read_csv(alpha / "alpha_conditional_best_validated.csv")
    if len(winners) != 20:
        raise AssertionError(f"Expected 20 archived alpha candidates; received {len(winners)}")
    for record in winners:
        energy = 3.0 * float(record["Xi"]) * (1.0 + float(record["Bi"]))
        if not math.isclose(energy, float(record["E"]), rel_tol=1e-8, abs_tol=1e-7):
            raise AssertionError("Archived candidate energy identity mismatch")
    print("PASS 20 candidate energy identities")
    print("PASS_ARCHIVED_PROVENANCE_COUNTS; no numerical integrator replay executed")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", required=True)
    parser.parse_args()
    check()
