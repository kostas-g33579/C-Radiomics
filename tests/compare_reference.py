#!/usr/bin/env python3
"""Run the radc CLI and compare its output with IBSI reference values.

A value passes if it equals the reference after rounding both to 3 significant
digits, or differs by no more than the tolerance. Exit status 1 if any fails.
"""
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
    parser.add_argument("--radc", required=True, help="path to the radc program")
    parser.add_argument("--image", required=True, help="NIfTI image")
    parser.add_argument("--mask", required=True, help="NIfTI mask")
    parser.add_argument("--reference", required=True,
                        help="CSV with family,feature,code,value,tolerance,consensus")
    parser.add_argument("--family", help="compare only this family")
    parser.add_argument("--bin-number", help="passed to radc")
    parser.add_argument("--bin-size", help="passed to radc")
    parser.add_argument("--bin-min-roi", action="store_true", help="passed to radc")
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
    # Reference files name a family without the aggregation code that radc appends.
    got = {(row["family"].split("/")[0], row["feature"], row["code"]): row["value"]
           for row in csv.DictReader(io.StringIO(run.stdout))}

    failed = 0
    print(f"{'family':<22}{'code':<6}{'feature':<36}{'expected':>10}{'got':>16}  result")
    for row in reference:
        value = got.get((row["family"], row["feature"], row["code"]))
        ok = value is not None and matches(
            float(row["value"]), float(value), float(row["tolerance"]))
        failed += not ok
        print(f"{row['family']:<22}{row['code']:<6}{row['feature']:<36}{row['value']:>10}"
              f"{value or 'missing':>16}  {'PASS' if ok else 'FAIL'}")
    print(f"{len(reference) - failed} of {len(reference)} passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
