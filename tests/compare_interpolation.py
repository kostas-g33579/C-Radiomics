#!/usr/bin/env python3
"""Compare src/interpolate.c with scipy.ndimage.map_coordinates.

usage: compare_interpolation.py <interp_check program>

Random images are resampled by both, at the grid positions the IBSI manual defines
(aligned centres, edge voxels repeated). Exit status 77 (skipped) without SciPy,
1 on any difference above 1e-5 of the value range.
"""
import math
import random
import subprocess
import sys

try:
    import numpy
    from scipy.ndimage import map_coordinates
except ImportError:
    print("SciPy is not installed: skipped")
    sys.exit(77)


def positions(n, step):
    if step == 1:
        return numpy.arange(n, dtype=float)
    points = math.ceil(n / step * (1 - 1e-12))
    return 0.5 * ((n - 1) - step * (points - 1)) + step * numpy.arange(points)


def main():
    program = sys.argv[1]
    generator = random.Random(1)
    failed, cases = [], 0
    for shape in ((5, 4, 3), (16, 16, 8), (2, 9, 1), (31, 7, 12)):
        for spacing in ((2.0, 2.0, 2.0), (0.7, 0.7, 0.7), (2.0468, 1.3, 1.0), (0.5, 3.0, 0.9)):
            nx, ny, nz = shape
            values = [generator.randint(-1000, 1000) for _ in range(nx * ny * nz)]
            image = numpy.array(values, dtype=float).reshape(nz, ny, nx)
            x, y, z = (positions(n, s) for n, s in zip(shape, spacing))
            grid = numpy.meshgrid(z, y, x, indexing="ij")
            for method, order in (("linear", 1), ("cubic-spline", 3)):
                cases += 1
                run = subprocess.run([program, method, *map(str, shape), *map(str, spacing)],
                                     input=" ".join(map(str, values)), capture_output=True,
                                     text=True, check=True)
                numbers = run.stdout.split()
                size = tuple(int(v) for v in numbers[:3])
                got = numpy.array(numbers[3:], dtype=float)
                expected = map_coordinates(image, grid, order=order, mode="nearest")
                name = "%s %s -> %s" % (method, shape, spacing)
                if size != (len(x), len(y), len(z)):
                    failed.append("%s: size %s" % (name, size))
                    continue
                worst = numpy.abs(got - expected.ravel()).max()
                if not worst <= 1e-5 * 2000:
                    failed.append("%s: differs by %g" % (name, worst))
    for line in failed:
        print("FAIL:", line)
    print("%d cases, %d failed" % (cases, len(failed)))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
