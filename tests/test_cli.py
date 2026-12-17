#!/usr/bin/env python3
"""Check the discretisation options of the radc CLI and what it writes to stderr."""
import subprocess
import sys


def main():
    radc, image, mask = sys.argv[1:4]
    failed = []

    def run(*options):
        return subprocess.run([radc, image, mask, *options], capture_output=True, text=True)

    def check(name, ok):
        if not ok:
            failed.append(name)

    def csv_only(out):
        lines = out.splitlines()
        return (lines[:1] == ["family,feature,code,value"]
                and all(line.startswith(("intensity_", "glcm_")) for line in lines[1:]))

    r = run()
    check("no bin option", r.returncode == 0 and csv_only(r.stdout)
          and "intensity_histogram" not in r.stdout and "glcm_" not in r.stdout
          and r.stderr.count("\n") == 1
          and "skipped intensity_histogram, glcm_3d_averaged, glcm_3d_merged" in r.stderr
          and "bin option is necessary" in r.stderr)

    r = run("--family", "intensity_statistics")
    check("statistics requested", r.returncode == 0 and r.stderr == "")

    for options, setting in (
            (("--bin-number", "6"), "fixed bin number 6, ROI range 1 to 6"),
            (("--bin-size", "1", "--bin-min", "-500"), "minimum -500 (user-set)"),
            (("--bin-size", "1", "--bin-min-roi"), "minimum 1 (ROI minimum)")):
        r = run(*options)
        check(setting, r.returncode == 0 and csv_only(r.stdout)
              and "intensity_histogram" in r.stdout
              and r.stderr.count("\n") == 1 and setting in r.stderr)

    for options in (
            ("--bin-size", "1"),
            ("--bin-size", "1", "--bin-min", "0", "--bin-min-roi"),
            ("--bin-number", "6", "--bin-min", "0"),
            ("--bin-min-roi",),
            ("--bin-size", "1", "--bin-min"),
            ("--family", "intensity_histogram"),
            ("--family", "glcm_3d_merged")):
        r = run(*options)
        check("rejects " + " ".join(options), r.returncode == 2 and r.stdout == "")

    # A set minimum above the data is an error, with no partial CSV.
    r = run("--bin-size", "1", "--bin-min", "2")
    check("minimum above ROI", r.returncode == 1 and r.stdout == "")

    for name in failed:
        print("FAIL:", name)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
