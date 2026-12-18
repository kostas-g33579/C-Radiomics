# Third party notices

C_Radiomics is under the BSD 3-Clause License (LICENSE), except for the material
below.

## PyRadiomics: marching cubes corner and edge definitions

- Used in: `src/marching_cubes_tables.h` (`gridAngles` and `vertList`, unchanged; the
  comments around them are ours).
- Source: `radiomics/src/cshape.c`, https://github.com/AIM-Harvard/pyradiomics
- Commit: `8ed579383b44806651c463d5e691f3b2b57522ab`
- Upstream credit: the source file names no further authors.
- Licence: BSD 3-Clause, `LICENSE.txt` of that repository:

```
Copyright 2017 Harvard Medical School

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the
following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following
disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following
disclaimer in the documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products
derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES,
INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY,
WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF
THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

## PyMCubes: marching cubes triangle table

- Used in: `src/marching_cubes_tables.h` (`triTable`, 256 cases, unchanged except for
  the name, there `triangle_table`).
- Source: `mcubes/src/marchingcubes.cpp`, https://github.com/pmneila/PyMCubes
- Commit: `649095092a629acdd1d9588d44d589ab7a9cae5b`
- Upstream credit: the source file names no further authors.
- Licence: BSD 3-Clause, `LICENSE` of that repository:

```
Copyright (c) 2012-2015, P. M. Neila
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

* Redistributions of source code must retain the above copyright notice, this
  list of conditions and the following disclaimer.

* Redistributions in binary form must reproduce the above copyright notice,
  this list of conditions and the following disclaimer in the documentation
  and/or other materials provided with the distribution.

* Neither the name of the copyright holder nor the names of its
  contributors may be used to endorse or promote products derived from
  this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

## IBSI test data: not covered by the licence of the code

No image is stored in this repository; `scripts/fetch_ibsi_data.sh` downloads them
from https://github.com/theibsi/data_sets.

These files are **not** under the licence of the code:

- `tests/reference/ibsi1_config_a.csv` to `ibsi1_config_e.csv`: IBSI reference
  values for the IBSI 1 CT radiomics phantom.
- `tests/golden/ct_config_a.csv`: feature values computed by this library from that
  phantom.
- The CT phantom tables in `README.md`, which repeat those values.

The CT phantom is licensed under Creative Commons Attribution-NonCommercial 3.0
Unported (https://creativecommons.org/licenses/by-nc/3.0/). Use these files for
non-commercial purposes only, with attribution: Lambin P. Radiomics Digital Phantom,
CancerData (2016), doi:10.17195/candat.2016.08.1.

The digital phantom is licensed CC BY 4.0. `tests/reference/ibsi1_digital_phantom.csv`
and `tests/golden/digital_phantom.csv` refer to it. Cite Zwanenburg A. et al., the
IBSI reference manual, arXiv:1612.07003.

## PyWavelets filter coefficients

The wavelet coefficients in `src/filter.c` are copied from PyWavelets 1.8.0
(https://github.com/PyWavelets/pywt), MIT licence:

    Copyright (c) 2006-2012 Filip Wasilewski <http://en.ig.ma/>
    Copyright (c) 2012-     The PyWavelets Developers <https://github.com/PyWavelets/pywt>

    Permission is hereby granted, free of charge, to any person obtaining a copy of
    this software and associated documentation files (the "Software"), to deal in
    the Software without restriction, including without limitation the rights to
    use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
    of the Software, and to permit persons to whom the Software is furnished to do
    so, subject to the following conditions:

    The above copyright notice and this permission notice shall be included in all
    copies or substantial portions of the Software.

    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
    IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
    FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
    AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
    LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
    OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
    SOFTWARE.

## pocketfft

`src/pocketfft.c` and `src/pocketfft.h` are copied unchanged from pocketfft, C
version, commit 81d171a6d5562e3aaa2c73489b70f564c633ff81
(https://gitlab.mpcdf.mpg.de/mtr/pocketfft, branch master), 3-clause BSD licence:

    Copyright (C) 2010-2019 Max-Planck-Society
    All rights reserved.

    Redistribution and use in source and binary forms, with or without modification,
    are permitted provided that the following conditions are met:

    * Redistributions of source code must retain the above copyright notice, this
      list of conditions and the following disclaimer.
    * Redistributions in binary form must reproduce the above copyright notice, this
      list of conditions and the following disclaimer in the documentation and/or
      other materials provided with the distribution.
    * Neither the name of the copyright holder nor the names of its contributors may
      be used to endorse or promote products derived from this software without
      specific prior written permission.

    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
    ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
    WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
    DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR
    ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
    (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
    LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON
    ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
    (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
    SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

## Release archive: zlib and the C library

`bin/radc` in the release archive is linked statically and therefore contains code of:

- **GNU C Library** (https://www.gnu.org/software/libc/), LGPL-2.1-or-later, as packaged
  by Ubuntu 22.04. The complete source of C_Radiomics is public, so the program can be
  rebuilt against a changed C library.
- **zlib** (http://zlib.net/), Copyright (C) 1995-2017 Jean-loup Gailly and Mark Adler:

      This software is provided 'as-is', without any express or implied
      warranty.  In no event will the authors be held liable for any damages
      arising from the use of this software.

      Permission is granted to anyone to use this software for any purpose,
      including commercial applications, and to alter it and redistribute it
      freely, subject to the following restrictions:

      1. The origin of this software must not be misrepresented; you must not
         claim that you wrote the original software. If you use this software
         in a product, an acknowledgment in the product documentation would be
         appreciated but is not required.
      2. Altered source versions must be plainly marked as such, and must not be
         misrepresented as being the original software.
      3. This notice may not be removed or altered from any source distribution.

## IBSI 2 validation data

Downloaded by `scripts/fetch_validation_data.sh`, not stored here:

- Images and masks: theibsi/data_sets, `ibsi_validation`, CC BY 3.0. Based on the
  Soft-tissue-Sarcoma collection of The Cancer Imaging Archive (Vallieres et al.,
  2015, doi:10.7937/K9/TCIA.2015.7GO2GSKS); prepared by A. Zwanenburg with MIRP.
  Cite as the data set's README says.
- Team results: https://github.com/theibsi/ibsi_2_data_analysis. That repository has
  no licence: its values are used for comparison and are not redistributed.

## IBSI 2 test data

Downloaded by the fetch script, not stored here:

- Digital phantoms: theibsi/data_sets, `ibsi_2_digital_phantom`, CC BY 4.0.
- Reference response maps and feature values:
  https://github.com/theibsi/ibsi_2_reference_data, CC0-1.0.
- CT phantom: the IBSI 1 CT phantom (CC BY-NC 3.0).

Stored here: `tests/reference/ibsi2_phase2_*.csv`, converted from the CC0 reference
values; they are measured on the CC BY-NC phantom.

Anyone who distributes a binary built from this code must include this notice.
