#!/usr/bin/env python3
"""Run the radc CLI and compare its output with IBSI reference values."""
import argparse
import csv
import io
import math
import subprocess
import sys


def matches(expected, got, tolerance):
    # Reference values are given to 3 significant digits.
    if not math.isfinite(got):
        return False
    return f"{got:.3g}" == f"{expected:.3g}" or abs(got - expected) <= tolerance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("--radc", "--image", "--mask", "--reference"):
        parser.add_argument(name, required=True)
    parser.add_argument("--family")
    parser.add_argument("--bin-number")
    parser.add_argument("--bin-size")
    parser.add_argument("--bin-min-roi", action="store_true")
    parser.add_argument("extra", nargs="*", help="further radc options, after --")
    args = parser.parse_args()

    with open(args.reference, newline="", encoding="utf-8") as f:
        reference = [row for row in csv.DictReader(f)
                     if args.family in (None, row["family"])]
    if not reference:
        sys.exit("no reference rows selected")

    command = [args.radc, args.image, args.mask]
    if args.family:
        command += ["--family", args.family]
    if args.bin_number:
        command += ["--bin-number", args.bin_number]
    if args.bin_size:
        command += ["--bin-size", args.bin_size]
    if args.bin_min_roi:
        command += ["--bin-min-roi"]
    command += args.extra
    run = subprocess.run(command, capture_output=True, text=True)
    if run.returncode != 0:
        sys.exit(f"radc failed ({run.returncode}): {run.stderr.strip()}")
    # The GLCM aggregation methods share their codes, so the family is part of the key.
    got = {(row["family"], row["code"]): row["value"]
           for row in csv.DictReader(io.StringIO(run.stdout))}

    failed = 0
    print(f"{'family':<22}{'code':<6}{'feature':<36}{'expected':>10}{'got':>16}  result")
    for row in reference:
        value = got.get((row["family"], row["code"]))
        ok = value is not None and matches(
            float(row["value"]), float(value), float(row["tolerance"]))
        failed += not ok
        print(f"{row['family']:<22}{row['code']:<6}{row['feature']:<36}{row['value']:>10}"
              f"{value or 'missing':>16}  {'PASS' if ok else 'FAIL'}")
    print(f"{len(reference) - failed} of {len(reference)} passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
