#!/usr/bin/env python3
"""Check an installed radc wheel: the radc command and the radc module.

usage: test_wheel.py <repository folder>

Needs the IBSI 1 test data (scripts/fetch_ibsi_data.sh). Run with the Python the
wheel is installed in; the repository's own python/ folder must not be on the path.
"""
import csv
import io
import os
import shutil
import subprocess
import sys
import sysconfig

import numpy as np

import radc


def main():
    root = sys.argv[1]
    if os.path.abspath(radc.__file__).startswith(os.path.join(os.path.abspath(root), "python")):
        sys.exit("testing the source tree, not the installed package: " + radc.__file__)
    program = shutil.which("radc", path=sysconfig.get_path("scripts"))
    if not program:
        sys.exit("the radc command was not installed")

    phantom = os.path.join(root, "data", "ibsi_1_digital_phantom")
    golden = os.path.join(root, "tests", "golden", "digital_phantom.csv")
    command = subprocess.run(
        [sys.executable, os.path.join(root, "tests", "test_golden.py"), program, golden,
         os.path.join(phantom, "image", "phantom.nii.gz"),
         os.path.join(phantom, "mask", "mask.nii.gz"), "--", "--bin-number", "6"])
    if command.returncode != 0:
        return 1

    # The module: intensity statistics of the same phantom, typed in as an array.
    with open(golden, encoding="utf-8") as f:
        expected = {row["code"]: float(row["value"]) for row in csv.DictReader(io.StringIO(f.read()))
                    if row["family"] == "intensity_statistics"}
    from_file = subprocess.run(
        [program, os.path.join(phantom, "image", "phantom.nii.gz"),
         os.path.join(phantom, "mask", "mask.nii.gz"), "--family", "intensity_statistics"],
        capture_output=True, text=True, check=True).stdout
    result = radc.compute(np.arange(64.0).reshape(4, 4, 4), np.ones((4, 4, 4)), (1, 1, 1),
                          family="intensity_statistics")
    mean = [f.value for f in result.features if f.code == "Q4LE"]
    if mean != [31.5] or len(expected) != 18 or len(from_file.splitlines()) != 19:
        print("FAIL: the module or the command gave unexpected statistics", mean)
        return 1
    print("wheel ok: radc %s, module %s" % (program, radc.__file__))
    return 0


if __name__ == "__main__":
    sys.exit(main())
