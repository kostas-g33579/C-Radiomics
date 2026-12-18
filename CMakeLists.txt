cmake_minimum_required(VERSION 3.16)
project(C_Radiomics VERSION 0.4.1 LANGUAGES C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()
add_compile_options(-Wall -Wextra -Wpedantic)

find_package(ZLIB REQUIRED)

set(RADC_SOURCES
  src/bindings.c
  src/discretise.c
  src/filter.c src/fft.c src/pocketfft.c
  src/glcm.c
  src/gldzm.c
  src/glrlm.c
  src/glszm.c
  src/hull.c
  src/mesh.c
  src/morphology.c
  src/histogram.c
  src/intensity.c
  src/ivh.c
  src/interpolate.c
  src/local.c
  src/ngldm.c
  src/ngtdm.c
  src/nifti_io.c
  src/pipeline.c
  src/roi.c
  src/zones.c)

# Static library for the program and tests, shared one for bindings (libradc.so).
add_library(radc STATIC ${RADC_SOURCES})
add_library(radc_shared SHARED ${RADC_SOURCES})
set_target_properties(radc_shared PROPERTIES OUTPUT_NAME radc)
foreach(library radc radc_shared)
  target_include_directories(${library} PUBLIC include)
  target_link_libraries(${library} PUBLIC ZLIB::ZLIB m)
endforeach()

add_executable(radc_cli apps/radc.c)
set_target_properties(radc_cli PROPERTIES OUTPUT_NAME radc)
target_link_libraries(radc_cli PRIVATE radc)

# pip builds through scikit-build-core: install the Python package and the program.
if(SKBUILD)
  install(FILES python/radc.py DESTINATION radc RENAME __init__.py)
  install(TARGETS radc_shared LIBRARY DESTINATION radc)
  install(TARGETS radc_cli RUNTIME DESTINATION ${SKBUILD_SCRIPTS_DIR})
  return()
endif()

find_package(Python3 REQUIRED COMPONENTS Interpreter)
enable_testing()
add_executable(test_radc tests/unit/test_radc.c)
target_link_libraries(test_radc PRIVATE radc)
target_include_directories(test_radc PRIVATE src)
add_test(NAME unit COMMAND test_radc WORKING_DIRECTORY ${CMAKE_BINARY_DIR})

# Convex hull against SciPy; reported as skipped if SciPy is not installed.
add_executable(hull_check tests/unit/hull_check.c)
target_link_libraries(hull_check PRIVATE radc)
target_include_directories(hull_check PRIVATE src)
add_test(NAME hull_scipy
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/compare_hull.py
    $<TARGET_FILE:hull_check> ${CMAKE_SOURCE_DIR}/data)
set_tests_properties(hull_scipy PROPERTIES SKIP_RETURN_CODE 77)

add_executable(interp_check tests/unit/interp_check.c)
target_link_libraries(interp_check PRIVATE radc)
add_test(NAME interpolation_scipy
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/compare_interpolation.py
    $<TARGET_FILE:interp_check>)
set_tests_properties(interpolation_scipy PROPERTIES SKIP_RETURN_CODE 77)

set(PHANTOM ${CMAKE_SOURCE_DIR}/data/ibsi_1_digital_phantom)
# The phantom is left unchanged by both discretisation methods.
add_test(NAME ibsi1_digital_phantom
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/compare_reference.py
    --radc $<TARGET_FILE:radc_cli>
    --image ${PHANTOM}/image/phantom.nii.gz
    --mask ${PHANTOM}/mask/mask.nii.gz
    --reference ${CMAKE_SOURCE_DIR}/tests/reference/ibsi1_digital_phantom.csv
    --bin-size 1 --bin-min-roi
    -- --texture all)
# IBSI configuration A: the first reference check of re-segmentation and binning.
set(CT ${CMAKE_SOURCE_DIR}/data/ibsi_1_ct_radiomics_phantom)
add_test(NAME ibsi1_config_a
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/compare_reference.py
    --radc $<TARGET_FILE:radc_cli>
    --image ${CT}/image/phantom.nii.gz
    --mask ${CT}/mask/mask.nii.gz
    --reference ${CMAKE_SOURCE_DIR}/tests/reference/ibsi1_config_a.csv
    --bin-size 25
    -- --bin-min -500 --round-intensities --reseg-min -500 --reseg-max 400
    --max-pair-voxels 200000 --texture all) # 114596 voxels, for the Moran and Geary references
# Configurations B to E. CT intensities are rounded on loading and after interpolation.
set(prepare_b --round-intensities --interpolate-2d 2 --interpolation linear
    --reseg-min -500 --reseg-max 400 --bin-number 32 --texture all)
set(prepare_c --round-intensities --interpolate-3d 2 --interpolation linear
    --reseg-min -1000 --reseg-max 400 --bin-size 25 --bin-min -1000 --ivh-bin-size 2.5)
set(prepare_d --round-intensities --interpolate-3d 2 --interpolation linear
    --reseg-sigma 3 --bin-number 32)
set(prepare_e --round-intensities --interpolate-3d 2 --interpolation cubic-spline
    --reseg-min -1000 --reseg-max 400 --reseg-sigma 3 --bin-number 32 --ivh-bin-number 1000)
foreach(config b c d e)
  add_test(NAME ibsi1_config_${config}
    COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/compare_reference.py
      --radc $<TARGET_FILE:radc_cli>
      --image ${CT}/image/phantom.nii.gz
      --mask ${CT}/mask/mask.nii.gz
      --reference ${CMAKE_SOURCE_DIR}/tests/reference/ibsi1_config_${config}.csv
      -- ${prepare_${config}} --max-pair-voxels 200000)
endforeach()
# The Python wrapper against the program; skipped without NumPy.
add_test(NAME python_bindings
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_python.py
    $<TARGET_FILE:radc_cli> $<TARGET_FILE:radc_shared> ${PHANTOM})
set_tests_properties(python_bindings PROPERTIES SKIP_RETURN_CODE 77)
add_test(NAME fft_numpy
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_fft.py
    $<TARGET_FILE:radc_shared>)
set_tests_properties(fft_numpy PROPERTIES SKIP_RETURN_CODE 77)
# The wavelet filters against PyWavelets, exactly; skipped where it is not installed.
add_test(NAME wavelet_pywt
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_wavelet_filters.py
    $<TARGET_FILE:radc_shared>)
set_tests_properties(wavelet_pywt PROPERTIES SKIP_RETURN_CODE 77)
add_test(NAME gabor_direct_fft
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_gabor.py
    $<TARGET_FILE:radc_shared> ${CMAKE_SOURCE_DIR}/data)
set_tests_properties(gabor_direct_fft PROPERTIES SKIP_RETURN_CODE 77)
# Python itself is not built with AddressSanitizer, so its runtime has to be loaded
# first. Leak detection is off there: it would report the interpreter's own memory.
if(CMAKE_C_FLAGS MATCHES "fsanitize=[a-z,]*address")
  execute_process(COMMAND ${CMAKE_C_COMPILER} -print-file-name=libasan.so
    OUTPUT_VARIABLE ASAN_RUNTIME OUTPUT_STRIP_TRAILING_WHITESPACE)
  set_tests_properties(python_bindings fft_numpy gabor_direct_fft wavelet_pywt PROPERTIES
    ENVIRONMENT "LD_PRELOAD=${ASAN_RUNTIME};ASAN_OPTIONS=detect_leaks=0")
endif()
# The full CSV against stored files; see tests/golden/README.md before changing one.
set(golden_digital_phantom_data ${PHANTOM})
set(golden_digital_phantom_options --bin-number 6)
set(golden_ct_config_a_data ${CT})
set(golden_ct_config_a_options --round-intensities --reseg-min -500 --reseg-max 400
    --bin-size 25 --bin-min -500 --max-pair-voxels 200000 --texture all)
foreach(golden digital_phantom ct_config_a)
  add_test(NAME golden_${golden}
    COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_golden.py
      $<TARGET_FILE:radc_cli> ${CMAKE_SOURCE_DIR}/tests/golden/${golden}.csv
      ${golden_${golden}_data}/image/phantom.nii.gz
      ${golden_${golden}_data}/mask/mask.nii.gz
      -- ${golden_${golden}_options})
endforeach()
# IBSI 2: phase 1 compares response maps, phase 2 features of the filtered CT phantom.
add_test(NAME ibsi2_mean_phase1
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/compare_response.py
    $<TARGET_FILE:radc_cli> ${CMAKE_SOURCE_DIR}/data mean)
set_tests_properties(ibsi2_mean_phase1 PROPERTIES SKIP_RETURN_CODE 77)
add_test(NAME ibsi2_log_phase1
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/compare_response.py
    $<TARGET_FILE:radc_cli> ${CMAKE_SOURCE_DIR}/data log)
set_tests_properties(ibsi2_log_phase1 PROPERTIES SKIP_RETURN_CODE 77)
add_test(NAME ibsi2_wavelet_phase1
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/compare_response.py
    $<TARGET_FILE:radc_cli> ${CMAKE_SOURCE_DIR}/data wavelet)
set_tests_properties(ibsi2_wavelet_phase1 PROPERTIES SKIP_RETURN_CODE 77)
add_test(NAME ibsi2_riesz_phase1
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/compare_response.py
    $<TARGET_FILE:radc_cli> ${CMAKE_SOURCE_DIR}/data riesz)
set_tests_properties(ibsi2_riesz_phase1 PROPERTIES SKIP_RETURN_CODE 77)
add_test(NAME ibsi2_simoncelli_phase1
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/compare_response.py
    $<TARGET_FILE:radc_cli> ${CMAKE_SOURCE_DIR}/data simoncelli)
set_tests_properties(ibsi2_simoncelli_phase1 PROPERTIES SKIP_RETURN_CODE 77)
add_test(NAME ibsi2_gabor_phase1
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/compare_response.py
    $<TARGET_FILE:radc_cli> ${CMAKE_SOURCE_DIR}/data gabor)
set_tests_properties(ibsi2_gabor_phase1 PROPERTIES SKIP_RETURN_CODE 77)
add_test(NAME ibsi2_laws_phase1
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/compare_response.py
    $<TARGET_FILE:radc_cli> ${CMAKE_SOURCE_DIR}/data laws)
set_tests_properties(ibsi2_laws_phase1 PROPERTIES SKIP_RETURN_CODE 77)
# The written image read back with nibabel; skipped where it is not installed.
add_test(NAME nifti_nibabel
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_nifti_roundtrip.py
    $<TARGET_FILE:radc_cli>)
set_tests_properties(nifti_nibabel PROPERTIES SKIP_RETURN_CODE 77)

set(ibsi2_a --round-intensities --reseg-min -1000 --reseg-max 400)
set(ibsi2_b --round-intensities --interpolate-3d 1 --interpolation cubic-spline
    --reseg-min -1000 --reseg-max 400)
set(ibsi2_1.A ${ibsi2_a})
set(ibsi2_1.B ${ibsi2_b})
set(ibsi2_2.A ${ibsi2_a} --filter mean --mean-support 5 --filter-dims 2d --boundary mirror)
set(ibsi2_2.B ${ibsi2_b} --filter mean --mean-support 5 --filter-dims 3d --boundary mirror)
set(ibsi2_3.A ${ibsi2_a} --filter log --log-sigma 1.5 --log-cutoff 4 --filter-dims 2d
    --boundary mirror)
set(ibsi2_3.B ${ibsi2_b} --filter log --log-sigma 1.5 --log-cutoff 4 --filter-dims 3d
    --boundary mirror)
set(ibsi2_6.A ${ibsi2_a} --filter wavelet --wavelet-family db3 --wavelet-subband LH
    --wavelet-level 1 --rotation-invariant --pooling average --filter-dims 2d
    --boundary mirror)
set(ibsi2_6.B ${ibsi2_b} --filter wavelet --wavelet-family db3 --wavelet-subband LLH
    --wavelet-level 1 --rotation-invariant --pooling average --filter-dims 3d
    --boundary mirror)
set(ibsi2_7.A ${ibsi2_a} --filter wavelet --wavelet-family db3 --wavelet-subband HH
    --wavelet-level 2 --rotation-invariant --pooling average --filter-dims 2d
    --boundary mirror)
set(ibsi2_7.B ${ibsi2_b} --filter wavelet --wavelet-family db3 --wavelet-subband HHH
    --wavelet-level 2 --rotation-invariant --pooling average --filter-dims 3d
    --boundary mirror)
set(ibsi2_4.A ${ibsi2_a} --filter laws --laws-kernels L5E5 --laws-energy 7
    --rotation-invariant --pooling max --filter-dims 2d --boundary mirror)
set(ibsi2_4.B ${ibsi2_b} --filter laws --laws-kernels L5E5E5 --laws-energy 7
    --rotation-invariant --pooling max --filter-dims 3d --boundary mirror)
set(ibsi2_5.A ${ibsi2_a} --filter gabor --gabor-sigma 5 --gabor-lambda 2 --gabor-gamma 1.5
    --rotation-invariant --gabor-theta-step pi/8 --pooling average --filter-dims 2d
    --boundary mirror)
set(ibsi2_5.B ${ibsi2_b} --filter gabor --gabor-sigma 5 --gabor-lambda 2 --gabor-gamma 1.5
    --rotation-invariant --gabor-theta-step pi/8 --pooling average --filter-dims 3d
    --boundary mirror)
set(ibsi2_8.A ${ibsi2_a} --filter simoncelli --simoncelli-level 1 --filter-dims 2d
    --boundary periodic)
set(ibsi2_8.B ${ibsi2_b} --filter simoncelli --simoncelli-level 1 --filter-dims 3d
    --boundary periodic)
set(ibsi2_9.A ${ibsi2_a} --filter simoncelli --simoncelli-level 2 --filter-dims 2d
    --boundary periodic)
set(ibsi2_9.B ${ibsi2_b} --filter simoncelli --simoncelli-level 2 --filter-dims 3d
    --boundary periodic)
foreach(id 1.A 1.B 2.A 2.B 3.A 3.B 4.A 4.B 5.A 5.B 6.A 6.B 7.A 7.B 8.A 8.B 9.A 9.B)
  add_test(NAME ibsi2_phase2_${id}
    COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/compare_reference.py
      --radc $<TARGET_FILE:radc_cli>
      --image ${CT}/image/phantom.nii.gz
      --mask ${CT}/mask/mask.nii.gz
      --reference ${CMAKE_SOURCE_DIR}/tests/reference/ibsi2_phase2_${id}.csv
      --family intensity_statistics
      -- ${ibsi2_${id}})
endforeach()
add_test(NAME cli
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_cli.py
    $<TARGET_FILE:radc_cli>
    ${PHANTOM}/image/phantom.nii.gz
    ${PHANTOM}/mask/mask.nii.gz)
add_test(NAME ibsi1_digital_phantom_fbn
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/compare_reference.py
    --radc $<TARGET_FILE:radc_cli>
    --image ${PHANTOM}/image/phantom.nii.gz
    --mask ${PHANTOM}/mask/mask.nii.gz
    --reference ${CMAKE_SOURCE_DIR}/tests/reference/ibsi1_digital_phantom.csv
    --bin-number 6
    -- --texture all)
