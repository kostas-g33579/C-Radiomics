#!/usr/bin/env python3
"""Compare the whole CSV of a radc run with a stored "golden" file, line by line.

usage: test_golden.py <radc program> <golden file> <image> <mask> [--update] -- [options]

The golden files notice any change of an output value, name or order, which the
reference tests (3 significant digits or a tolerance) may not. --update rewrites the
file; see tests/golden/README.md for when that is allowed.
"""
import difflib
import subprocess
import sys


def main():
    arguments, options = sys.argv[1:], []
    if "--" in arguments:
        split = arguments.index("--")
        arguments, options = arguments[:split], arguments[split + 1:]
    update = "--update" in arguments
    arguments = [a for a in arguments if a != "--update"]
    program, golden, image, mask = arguments

    run = subprocess.run([program, image, mask, *options], capture_output=True, text=True)
    if run.returncode != 0:
        print("radc failed (%d): %s" % (run.returncode, run.stderr.strip()))
        return 1
    if update:
        with open(golden, "w", encoding="utf-8", newline="\n") as f:
            f.write(run.stdout)
        print("written:", golden)
        return 0

    with open(golden, encoding="utf-8") as f:
        expected = f.read()
    if run.stdout == expected:
        print("%d lines equal" % len(expected.splitlines()))
        return 0
    difference = difflib.unified_diff(expected.splitlines(), run.stdout.splitlines(),
                                      golden, "this run", lineterm="", n=0)
    for number, line in enumerate(difference):
        if number == 40:
            print("...")
            break
        print(line)
    return 1


if __name__ == "__main__":
    sys.exit(main())
