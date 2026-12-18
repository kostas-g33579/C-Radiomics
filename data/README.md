# data/

Not in git. Run `scripts/fetch_ibsi_data.sh` to download the IBSI test data here.

Expected layout after the script:

    data/ibsi_1_digital_phantom/image/phantom.nii.gz
    data/ibsi_1_digital_phantom/mask/mask.nii.gz
    data/ibsi_1_ct_radiomics_phantom/image/phantom.nii.gz
    data/ibsi_1_ct_radiomics_phantom/mask/mask.nii.gz
    data/ibsi_2_digital_phantom/<name>/image/<name>.nii.gz
    data/ibsi_2_reference/reference_values.csv
    data/ibsi_2_reference/response_maps/<test>-ValidCRM.nii

Licences: digital phantom CC BY 4.0; CT phantom CC BY-NC 3.0 (non-commercial).

`scripts/fetch_validation_data.sh` adds the data of the validation phase (M9), about
350 MB:

    data/ibsi_validation/nifti/STS_001/CT_image.nii.gz
    data/ibsi_2_data_analysis/phase_3/<team>/STS_001_CT.csv
