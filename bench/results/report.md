Cases: 10 glioma and 10 meningioma, t1c, ROI 417 to 212699 voxels (median 27272).
Left out: BraTS-MEN-00016-000, 28545 grey levels at bin width 25.
Versions: PyRadiomics 3.1.1.dev111+g8ed579383, SimpleITK 2.6.0, NumPy 2.5.5, Python 3.14.4.
Features compared: 102. Equal to 1e-6: 89. Different for a known cause: 13. Unexplained: 0.

| PyRadiomics features | Largest relative difference | Cause |
|---|---|---|
| firstorder_Kurtosis | 1.4 | PyRadiomics does not subtract 3 |
| shape_MeshVolume, shape_SurfaceArea, shape_SurfaceVolumeRatio, shape_Sphericity | 0.0018 | PyRadiomics meshes with a 128-case table that leaves gaps at ambiguous faces; radc uses all 256 cases |
| shape_MajorAxisLength, shape_MinorAxisLength, shape_LeastAxisLength | 0.0012 | the voxel covariance is divided by N there, by N - 1 here |
| ngtdm_Coarseness, ngtdm_Contrast, ngtdm_Busyness, ngtdm_Complexity, ngtdm_Strength | 0.0001 | a ROI voxel without a neighbour is counted there, left out here as IBSI requires |

| Family | radc (ms) | PyRadiomics (ms) | Ratio |
|---|---|---|---|
| firstorder | 85 | 231 | 2.7 |
| shape | 160 | 354 | 2.2 |
| glcm | 183 | 719 | 3.9 |
| glrlm | 169 | 237 | 1.4 |
| glszm | 155 | 231 | 1.5 |
| ngtdm | 134 | 229 | 1.7 |
| gldm | 139 | 230 | 1.7 |
| one call, all | 521 | 938 | 1.8 |

Median per case, one thread, images already loaded. In the last row radc computes 202
values and PyRadiomics 107. radc works on the whole image; PyRadiomics first crops to the
ROI. Each single-family time includes the preparation every call repeats.
