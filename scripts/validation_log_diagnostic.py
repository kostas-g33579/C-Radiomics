#!/usr/bin/env python3
"""LoG diagnostic on validation patient STS_001, post hoc (docs/validation.md).

usage: validation_log_diagnostic.py <radc program>

Changes one thing at a time in a NumPy/SciPy LoG (padding, truncation, kernel
normalisation, filter before or after interpolation) and prints mean, variance and
minimum in the ROI for MR and PET. radc only interpolates. No team values are used or
printed. Run from the repository folder; needs NumPy, SciPy and the validation data.
"""
import gzip, os, struct, subprocess, sys, tempfile
import numpy as np
from scipy import ndimage

radc = sys.argv[1]
folder = 'data/ibsi_validation/nifti/STS_001'
tmp = tempfile.mkdtemp()


def read(path):
    with (gzip.open if path.endswith('.gz') else open)(path, 'rb') as f:
        data = f.read()
    shape = struct.unpack_from('<3h', data, 42)
    kind = {2: '<u1', 4: '<i2', 8: '<i4', 16: '<f4', 64: '<f8', 512: '<u2'}[struct.unpack_from('<h', data, 70)[0]]
    offset = int(struct.unpack_from('<f', data, 108)[0])
    slope, inter = struct.unpack_from('<2f', data, 112)
    values = np.frombuffer(data, kind, int(np.prod(shape)), offset).astype(float)
    if slope != 0 and np.isfinite(slope):
        values = slope * values + inter
    return values.reshape(shape, order='F'), struct.unpack_from('<3f', data, 80), data[:352]


def write(path, values, header):
    head = bytearray(header)
    struct.pack_into('<h', head, 70, 64)
    struct.pack_into('<h', head, 72, 64)
    struct.pack_into('<f', head, 108, 352.0)
    struct.pack_into('<2f', head, 112, 0.0, 0.0)
    with open(path, 'wb') as f:
        f.write(bytes(head) + values.astype('<f8').tobytes(order='F'))


def interpolated(image, mask, out, method, spacing):
    """The image on the interpolated grid, as radc makes it (a support-1 mean changes nothing)."""
    subprocess.run([radc, image, mask, '--interpolate-3d', spacing, '--interpolation', method,
                    '--filter', 'mean', '--mean-support', '1', '--filter-dims', '3d', '--boundary', 'mirror',
                    '--family', 'intensity_statistics', '--write-response', out,
                    '--response-type', 'float64'], check=True, capture_output=True)
    return read(out)[0]


def kernel(sigma, half, zero_sum=False, unit_gaussian=False):
    k = np.arange(-half, half + 1.0)
    x, y, z = np.meshgrid(k, k, k, indexing='ij')
    r2 = x * x + y * y + z * z
    gauss = np.exp(-r2 / (2 * sigma ** 2))
    gauss /= gauss.sum() if unit_gaussian else (np.sqrt(2 * np.pi) * sigma) ** 3
    out = -(3 - r2 / sigma ** 2) / sigma ** 2 * gauss
    return out - out.mean() if zero_sum else out


def convolve(image, k, mode):
    h = k.shape[0] // 2
    padded = np.pad(image, h, mode=mode)
    size = [ndimage_size(n + 2 * h) for n in padded.shape]
    full = np.fft.irfftn(np.fft.rfftn(padded, size) * np.fft.rfftn(k, size), size)
    return full[tuple(slice(2 * h, 2 * h + n) for n in image.shape)]


def ndimage_size(n):
    from scipy.fft import next_fast_len
    return next_fast_len(n)


for name, spacing, lower, upper in (('MR_T1', '1', 0, np.inf), ('PET', '3', 0, np.inf)):
    image_path, mask_path = '%s/%s_image.nii.gz' % (folder, name), '%s/%s_mask.nii.gz' % (folder, name)
    image = interpolated(image_path, mask_path, os.path.join(tmp, 'i.nii'), 'cubic-spline', spacing)
    header = open(os.path.join(tmp, 'i.nii'), 'rb').read(352)
    roi = interpolated(mask_path, mask_path, os.path.join(tmp, 'm.nii'), 'linear', spacing) >= 0.5
    roi &= (image >= lower) & (image <= upper)
    sigma = 3.0 / float(spacing)
    half = int(np.floor(4 * sigma + 0.5))

    def show(label, response):
        v = response[roi]
        print('  %-52s mean %10.6f  var %10.6g  min %10.6g' % (label, v.mean(), v.var(), v.min()), flush=True)

    print('=== %s (sigma %.3g voxels, half width %d, %d ROI voxels)' % (name, sigma, half, roi.sum()))
    k = kernel(sigma, half)
    print('  kernel sum as sampled: %.3e; image mean %.1f; their product %.4f' % (k.sum(), image[roi].mean(), k.sum() * image[roi].mean()))
    show('as radc (sampled eq. 4.2, mirror)', convolve(image, k, 'symmetric'))
    for mode, label in (('constant', 'zero'), ('edge', 'nearest'), ('wrap', 'periodic')):
        show('padding: ' + label, convolve(image, k, mode))
    for d in (3, 5, 6):
        show('truncation: d = %d' % d, convolve(image, kernel(sigma, int(np.floor(d * sigma + 0.5))), 'symmetric'))
    show('kernel shifted to sum to zero', convolve(image, kernel(sigma, half, zero_sum=True), 'symmetric'))
    show('normalised Gaussian, then shifted to sum to zero',
         convolve(image, kernel(sigma, half, unit_gaussian=True, zero_sum=True), 'symmetric'))
    show('Gaussian factor normalised to sum 1', convolve(image, kernel(sigma, half, unit_gaussian=True), 'symmetric'))
    show('scipy gaussian_laplace (separable, truncate 4)', ndimage.gaussian_laplace(image, sigma, mode='reflect', truncate=4.0))
    show('image rounded to integers first', convolve(np.round(image), k, 'symmetric'))
    show('image in float32', convolve(image.astype(np.float32).astype(float), k.astype(np.float32).astype(float), 'symmetric'))
    # Order: filter on the original grid (sigma per axis), then interpolate the response.
    original, sp, head = read(image_path)
    response = ndimage.gaussian_laplace(original, [3.0 / s for s in sp], mode='reflect', truncate=4.0)
    write(os.path.join(tmp, 'r.nii'), response, head)
    show('order: filter first (per-axis sigma), then interpolate',
         interpolated(os.path.join(tmp, 'r.nii'), mask_path, os.path.join(tmp, 'o.nii'), 'cubic-spline', spacing))
