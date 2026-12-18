"""Python interface to the radc library (IBSI radiomics features), through ctypes.

    import radc
    result = radc.compute(image, mask, spacing=(1.0, 1.0, 3.0), bin_number=32)
    result.value("glcm_3d_merged", "ACUI")

The arrays are 3D and indexed [x, y, z], as nibabel returns them. Arrays from
SimpleITK are indexed [z, y, x]: pass array.transpose(2, 1, 0). Settings have the
names and meanings of the command line options (docs/cli.md). The shared library is
looked for in the RADC_LIBRARY environment variable, then next to this file (pip
package), in ../build/libradc.so (source tree) and ../lib/libradc.so (release
archive).
"""
import ctypes
import math
import os
from typing import NamedTuple

import numpy as np

__all__ = ["compute", "Feature", "Result", "RadcError"]

_MAX_ROWS = 640       # RADC_MAX_ROWS
_LOG_SIZE = 8192      # RADC_LOG_SIZE
_ERROR_SIZE = 512

_VOLUME = np.ctypeslib.ndpointer(dtype=np.float64, ndim=3, flags="F_CONTIGUOUS")
_VALUES = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
_STRINGS = ctypes.POINTER(ctypes.c_char_p)


class RadcError(ValueError):
    """The library refused the input or could not compute."""


class Feature(NamedTuple):
    family: str
    name: str
    code: str     # IBSI code
    value: float  # nan where undefined


class Result(NamedTuple):
    features: list  # of Feature, in the order of the CLI
    notes: list     # settings used and anything skipped, as the CLI prints them
    partial: bool   # True if a family or feature was left out (CLI exit status 3)

    def value(self, family, code):
        """The value of one feature; KeyError if it was not computed.

        'family' may be given with or without the aggregation code:
        "glcm_3d_merged" or "glcm_3d_merged/IAZD". 'code' is the IBSI code or the
        feature name; a code two features share (BC2M, GBPN) needs the name.
        """
        found = [f for f in self.features
                 if family in (f.family, f.family.split("/")[0]) and code in (f.code, f.name)]
        if len(found) != 1:
            raise KeyError((family, code))
        return found[0].value


_library = None


def _load():
    global _library
    if _library is None:
        here = os.path.dirname(os.path.abspath(__file__))
        path = os.environ.get("RADC_LIBRARY")
        if not path:
            places = (("libradc.so",), ("..", "build", "libradc.so"),
                      ("..", "lib", "libradc.so"))
            found = [os.path.join(here, *p) for p in places]
            path = next((p for p in found if os.path.exists(p)), found[1])
        library = ctypes.CDLL(path)
        size, double, integer = ctypes.c_size_t, ctypes.c_double, ctypes.c_int
        text = ctypes.c_char_p
        library.radc_features.restype = integer
        library.radc_features.argtypes = [
            _VOLUME, _VOLUME, size, size, size, double, double, double,
            text, text, text, integer, double, double, text, text, text, text, integer, integer, text, text, integer, double, double, double, double, double, integer, text, integer, double, double, integer, double,
            integer, integer,
            double, double, double,
            double, integer, text, integer, ctypes.c_longlong,
            size, _VALUES, _STRINGS, _STRINGS, _STRINGS,
            ctypes.POINTER(size), ctypes.POINTER(integer), text, size, text, size]
        _library = library
    return _library


def compute(image, mask, spacing, *, family=None, texture=None, filter=None,
            mean_support=None, log_sigma=None, log_cutoff=None, filter_dims=None, boundary=None,
            wavelet_family=None, wavelet_subband=None, wavelet_level=None,
            rotation_invariant=False, pooling=None,
            laws_kernels=None, laws_energy=None,
            gabor_sigma=None, gabor_lambda=None, gabor_gamma=None, gabor_theta=None,
            gabor_theta_step=None, simoncelli_level=None, riesz_order=None, bin_number=None, bin_size=None,
            bin_min=None, bin_min_roi=False, ivh_bin_size=None, ivh_bin_number=None,
            round_intensities=False, reseg_min=None,
            reseg_max=None, reseg_sigma=None, interpolate_3d=None, interpolate_2d=None,
            interpolation=None, max_levels=None, max_pair_voxels=None):
    """Compute the features of the region where mask > 0.5.

    image, mask: 3D arrays of the same shape, indexed [x, y, z]; not changed.
    spacing: voxel size (x, y, z) in mm.
    The keyword arguments are the command line options with "_" for "-". There is no
    default discretisation: without bin_number or bin_size only the intensity
    statistics and morphology are computed.

    Returns a Result. Raises RadcError for invalid settings or input.
    """
    image = np.asfortranarray(image, dtype=np.float64)
    mask = np.asfortranarray(mask, dtype=np.float64)
    if image.ndim != 3 or image.shape != mask.shape:
        raise RadcError("image and mask must be 3D arrays of the same shape")
    if len(spacing) != 3:
        raise RadcError("spacing needs three values")
    if interpolate_2d is not None and interpolate_3d is not None:
        raise RadcError("interpolate_2d and interpolate_3d exclude each other")
    for name, count in (("bin_number", bin_number), ("ivh_bin_number", ivh_bin_number),
                        ("mean_support", mean_support),
                        ("wavelet_level", wavelet_level),
                        ("simoncelli_level", simoncelli_level),
                        ("max_levels", max_levels)):
        if count is not None and not 1 <= count <= 1 << 24:
            raise RadcError(name + " is out of range")
    if laws_energy is not None and not 0 <= laws_energy <= 1000:
        raise RadcError("laws_energy is out of range")
    if max_pair_voxels is not None and max_pair_voxels < 0:
        raise RadcError("max_pair_voxels is out of range")

    def number(x):
        if x is None:
            return math.nan
        if not math.isfinite(x):
            raise RadcError("settings must be finite numbers")
        return float(x)

    def string(x):
        return None if x is None else x.encode()

    values = np.empty(_MAX_ROWS)
    families, names, codes = ((ctypes.c_char_p * _MAX_ROWS)() for _ in range(3))
    count, partial = ctypes.c_size_t(), ctypes.c_int()
    log = ctypes.create_string_buffer(_LOG_SIZE)
    error = ctypes.create_string_buffer(_ERROR_SIZE)
    in_plane = interpolate_2d is not None
    status = _load().radc_features(
        image, mask, *image.shape, *map(float, spacing),
        string(family), string(texture), string(filter), mean_support or 0,
        number(log_sigma), number(log_cutoff), string(filter_dims), string(boundary),
        string(wavelet_family), string(wavelet_subband), wavelet_level or 0,
        bool(rotation_invariant), string(pooling), string(laws_kernels),
        -1 if laws_energy is None else laws_energy,
        number(gabor_sigma), number(gabor_lambda), number(gabor_gamma), number(gabor_theta),
        number(gabor_theta_step), simoncelli_level or 0,
        string(riesz_order if riesz_order is None or isinstance(riesz_order, str)
               else ",".join(str(int(k)) for k in riesz_order)),
        bin_number or 0, number(bin_size), number(bin_min),
        bool(bin_min_roi), number(ivh_bin_size), ivh_bin_number or 0,
        bool(round_intensities), number(reseg_min), number(reseg_max),
        number(reseg_sigma), number(interpolate_2d if in_plane else interpolate_3d),
        in_plane, string(interpolation), max_levels or 0,
        -1 if max_pair_voxels is None else max_pair_voxels,
        _MAX_ROWS, values, families, names, codes,
        ctypes.byref(count), ctypes.byref(partial), log, len(log), error, len(error))
    if status != 0:
        raise RadcError(error.value.decode())

    features = [Feature(families[i].decode(), names[i].decode(), codes[i].decode(),
                        float(values[i])) for i in range(count.value)]
    return Result(features, log.value.decode().splitlines(), bool(partial.value))
