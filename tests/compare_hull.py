#!/usr/bin/env python3
"""Compare the convex hull of src/hull.c with scipy.spatial.ConvexHull.

usage: compare_hull.py <hull_check program> <data folder>

Volume and area are compared on random integer point sets and on the mesh vertices
of the two IBSI phantom masks (in mm). Degenerate sets must give nan and a note on
stderr. Exit status 77 (skipped) without SciPy, 1 on any difference.
"""
import os
import random
import subprocess
import sys

try:
    import numpy
    from scipy.spatial import ConvexHull
except ImportError:
    print("SciPy is not installed: skipped")
    sys.exit(77)


def main():
    program, data = sys.argv[1:3]
    failed = []
    cases = 0

    def run(*arguments, points=None):
        text = None if points is None else "".join("%d %d %d\n" % tuple(p) for p in points)
        return subprocess.run([program, *arguments], input=text, capture_output=True,
                              text=True, check=True)

    def compare(name, points, scale=(1.0, 1.0, 1.0)):
        nonlocal cases
        cases += 1
        # 'scale' turns the points into integer physical coordinates for both codes.
        scaled = numpy.asarray(points, dtype=float) * scale
        reference = ConvexHull(scaled)
        volume, area = map(float, run("points", points=numpy.rint(scaled)).stdout.split())
        for label, got, expected in (("volume", volume, reference.volume),
                                     ("area", area, reference.area)):
            if not abs(got - expected) <= 1e-9 * expected:
                failed.append("%s: %s %.12g, SciPy %.12g" % (name, label, got, expected))

    # Small ranges give many duplicate and coplanar points.
    generator = random.Random(1)
    for size in (4, 5, 8, 20, 100, 1000, 5000):
        for span in (1, 2, 5, 50, 30000):
            for repeat in range(3):
                points = [[generator.randint(-span, span) for _ in range(3)]
                          for _ in range(size)]
                if numpy.linalg.matrix_rank(numpy.asarray(points) - points[0]) < 3:
                    continue
                compare("random n=%d span=%d #%d" % (size, span, repeat), points)

    for phantom in ("ibsi_1_digital_phantom", "ibsi_1_ct_radiomics_phantom"):
        mask = os.path.join(data, phantom, "mask", "mask.nii.gz")
        if not os.path.exists(mask):
            failed.append("missing " + mask + " (run scripts/fetch_ibsi_data.sh)")
            continue
        lines = run("mesh", mask).stdout.splitlines()
        half = [float(s) / 2 for s in lines[-1].split()[1:]]
        vertices = numpy.array([line.split() for line in lines[:-1]], dtype=int)
        # In micrometres, so that the coordinates stay integers below 2^19.
        compare(phantom + " mesh", vertices, [round(h * 1000) for h in half])

    degenerate = {
        "no points": [],
        "one point": [[1, 2, 3]],
        "three points": [[0, 0, 0], [1, 0, 0], [0, 1, 0]],
        "four equal points": [[2, 2, 2]] * 4,
        "collinear": [[i, 2 * i, 3 * i] for i in range(10)],
        "coplanar": [[x, y, x + y] for x in range(5) for y in range(5)],
    }
    for name, points in degenerate.items():
        cases += 1
        result = run("points", points=points)
        if result.stdout.split() != ["nan", "nan"] or "degenerate" not in result.stderr:
            failed.append(name + ": expected nan with a note")

    for line in failed:
        print("FAIL:", line)
    print("%d cases, %d failed" % (cases, len(failed)))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
