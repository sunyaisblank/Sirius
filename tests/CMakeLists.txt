# One executable per subject area; names follow docs/STYLE.md section 10.
# GoogleTest labels are generated from the policy in generate-ctest-labels.py;
# operational CTest registrations and their labels live here.

include(GoogleTest)

set(sirius_test_main GTest::gtest_main)
if(WIN32)
    add_library(sirius_windows_test_main STATIC support/windows_main.cpp)
    target_link_libraries(sirius_windows_test_main PUBLIC GTest::gtest sirius_base)
    sirius_configure_target(sirius_windows_test_main CONTRACT_MODE 2)
    set(sirius_test_main sirius_windows_test_main)
endif()

# A required operational profile may not convert missing capabilities or
# degenerate fixtures into green evidence. GoogleTest discovery normally maps
# GTEST_SKIP() to CTest's successful skip state. Force-include a test-only
# policy header which turns GTEST_SKIP into a fatal assertion in that profile.
if(SIRIUS_REQUIRE_VULKAN_RUNTIME)
    if(MSVC)
        add_compile_options(
            "$<$<COMPILE_LANGUAGE:CXX>:/FI${CMAKE_CURRENT_SOURCE_DIR}/support/fail_on_skip.h>")
    else()
        add_compile_options(
            "$<$<COMPILE_LANGUAGE:CXX>:-include${CMAKE_CURRENT_SOURCE_DIR}/support/fail_on_skip.h>")
    endif()
endif()

add_executable(sirius_base_tests
    base/contracts_test.cpp
    base/error_test.cpp
    base/sha256_test.cpp
)

target_link_libraries(sirius_base_tests PRIVATE sirius_base ${sirius_test_main})
target_include_directories(sirius_base_tests PRIVATE "${CMAKE_SOURCE_DIR}/tests")

# Death tests require enforce semantics regardless of build type.
sirius_configure_target(sirius_base_tests CONTRACT_MODE 2)

gtest_discover_tests(
    sirius_base_tests
    PROPERTIES
        LABELS "Correctness")

# Each module directory receives the generated label file as a CTest
# include processed after its discovery include: CTest scopes test properties
# per directory, so the attachment happens per module, guarded by if(TEST).
foreach(module core oracle backend render app)
    add_subdirectory(${module})
    set_property(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/${module}" APPEND
        PROPERTY TEST_INCLUDE_FILES
            "${CMAKE_CURRENT_SOURCE_DIR}/labels/CTestLabels.cmake")
endforeach()

# The base suite lives in this directory; label it here too.
set_property(DIRECTORY APPEND
    PROPERTY TEST_INCLUDE_FILES
        "${CMAKE_CURRENT_SOURCE_DIR}/labels/CTestLabels.cmake")

# Source-to-CTest governance rejects unlabelled dynamic registration, and the
# operating-model verifier requires every P/E acceptance criterion as a
# Mandatory-backed obligation.
set(SIRIUS_CTEST_CAPABILITY_ARGUMENTS)
if(NOT TARGET sirius_backend)
    list(APPEND SIRIUS_CTEST_CAPABILITY_ARGUMENTS --without-vulkan-backend)
endif()
if(NOT TARGET sirius_backend OR NOT TARGET sirius_kernels)
    list(APPEND SIRIUS_CTEST_CAPABILITY_ARGUMENTS --without-vulkan-render)
endif()
configure_file(
    operational/evidence_governance.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/evidence_governance.cmake"
    @ONLY)
add_test(
    NAME OperationalEvidence.SourceAndIdealGovernanceRejectUncoveredClaims
    COMMAND "${CMAKE_COMMAND}"
        -DSIRIUS_TEST_CONFIG=$<CONFIG>
        -P "${CMAKE_CURRENT_BINARY_DIR}/evidence_governance.cmake")
set_tests_properties(
    OperationalEvidence.SourceAndIdealGovernanceRejectUncoveredClaims
    PROPERTIES
        LABELS "Mandatory;Operational"
        TIMEOUT 30)

add_test(
    NAME OperationalBuildPolicy.ReleaseCannotWeakenGates
    COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/scripts/verify-build-policy.py" --self-test)
set_tests_properties(
    OperationalBuildPolicy.ReleaseCannotWeakenGates
    PROPERTIES
        LABELS "Mandatory;Operational"
        TIMEOUT 10)

add_test(
    NAME OperationalRetainedShaders.OptionalCapabilitiesPreserveFloatControls
    COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/operational/retained_shader_controls_test.py")
set_tests_properties(
    OperationalRetainedShaders.OptionalCapabilitiesPreserveFloatControls
    PROPERTIES
        LABELS "Mandatory;Operational"
        TIMEOUT 10)

add_test(
    NAME OperationalBuildGate.ReleaseInstallRequiresExactPassedEstate
    COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/scripts/verify-build-gate.py" --self-test)
set_tests_properties(
    OperationalBuildGate.ReleaseInstallRequiresExactPassedEstate
    PROPERTIES
        LABELS "Mandatory;Operational"
        TIMEOUT 10)

if(WIN32)
    # The gate self-test exercises 478 rejection controls. A Windows profile
    # took 15.8 s across 35k final-path queries and 17k file opens, and 411 s
    # on a workstation busy with other builds. The other script checks slowed
    # to 54 s, 256 s and 33 s. These limits only bound a hang; they are
    # separate from the renderer and CI acceptance deadlines.
    set_tests_properties(
        OperationalBuildGate.ReleaseInstallRequiresExactPassedEstate
        PROPERTIES TIMEOUT 900)
    set_tests_properties(
        OperationalEvidence.SourceAndIdealGovernanceRejectUncoveredClaims
        PROPERTIES TIMEOUT 180)
endif()

# External platform/device evidence is admitted only through a strict schema.
# This local negative control does not attest hardware; it proves fabricated,
# software-device, wrong-resolution, substituted-model/revision, and
# tampered-artifact records are rejected.
add_test(
    NAME OperationalAttestation.FalseExternalEvidenceIsRejected
    COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/scripts/verify-attestation.py" --self-test
        --render-test-executable "$<TARGET_FILE:sirius_render_tests>")
set_tests_properties(
    OperationalAttestation.FalseExternalEvidenceIsRejected
    PROPERTIES
        LABELS "Mandatory;Operational"
        # The self-test hashes the full governed product repeatedly. Hosted
        # macOS runners have exceeded 30 seconds under load; retain margin
        # without weakening any verifier assertion.
        TIMEOUT 120)
if(WIN32)
    set_tests_properties(
        OperationalAttestation.FalseExternalEvidenceIsRejected PROPERTIES TIMEOUT 600)
endif()

# The two native runtime domains have one cross-platform producer with a
# fail-closed host/device policy. Its local self-test is metadata-only: actual
# Windows Vulkan completion remains external evidence.
add_test(
    NAME OperationalAttestation.PreflightAndNativeRuntimeRejectFalseHostDevice
    COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/scripts/validate-native-runtime.py" --self-test)
set_tests_properties(
    OperationalAttestation.PreflightAndNativeRuntimeRejectFalseHostDevice
    PROPERTIES
        LABELS "Mandatory;Operational"
        TIMEOUT 30)

# A valid individual record is still insufficient for release. Admission must
# cover every external domain exactly once, bind the current clean revision,
# and produce a deterministic receipt for compile/runtime comparison.
add_test(
    NAME OperationalAlignment.IncompleteOrAmbiguousAttestationSetIsRejected
    COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/scripts/verify-alignment.py" --self-test)
set_tests_properties(
    OperationalAlignment.IncompleteOrAmbiguousAttestationSetIsRejected
    PROPERTIES
        LABELS "Mandatory;Operational"
        TIMEOUT 30)

configure_file(
    operational/alignment_receipt_integrity.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/alignment_receipt_integrity.cmake"
    @ONLY)
add_test(
    NAME OperationalAlignment.InstalledReceiptTamperingBlocksReadiness
    COMMAND "${CMAKE_COMMAND}"
        -DSIRIUS_BINARY=$<TARGET_FILE:sirius>
        -DSIRIUS_RESOURCE_SOURCE=$<TARGET_FILE_DIR:sirius>/resources
        -P "${CMAKE_CURRENT_BINARY_DIR}/alignment_receipt_integrity.cmake")
set_tests_properties(
    OperationalAlignment.InstalledReceiptTamperingBlocksReadiness
    PROPERTIES
        LABELS "Mandatory;Operational"
        TIMEOUT 30)

# Installation is part of the operating model, not a packaging afterthought.
# This test relocates a staged prefix, initialises from a hostile working
# directory, renders through the CPU path, and proves a missing mandatory
# resource declines loudly.
configure_file(
    operational/volume_initialization.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/volume_initialization.cmake"
    @ONLY)
add_test(
    NAME OperationalVolume.InstallRelocateInitialiseAndFailClosed
    COMMAND "${CMAKE_COMMAND}"
        -DSIRIUS_TEST_CONFIG=$<CONFIG>
        -DSIRIUS_BACKEND_TESTS=$<TARGET_FILE:sirius_backend_tests>
        -P "${CMAKE_CURRENT_BINARY_DIR}/volume_initialization.cmake")
set_tests_properties(
    OperationalVolume.InstallRelocateInitialiseAndFailClosed
    PROPERTIES
        LABELS "Mandatory;Operational"
        RUN_SERIAL TRUE
        TIMEOUT 600)

# Real stub processes exercise exit status, image ownership and logs on every
# host. This check does not invoke Sirius or require a configured renderer.
add_test(
    NAME OperationalScripts.RenderFailuresAndMissingOutputsPropagate
    COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/operational/render_workflow_test.py")
set_tests_properties(
    OperationalScripts.RenderFailuresAndMissingOutputsPropagate
    PROPERTIES
        LABELS "Mandatory;Operational"
        ENVIRONMENT "SIRIUS_CMAKE=${CMAKE_COMMAND}"
        TIMEOUT 30)
if(WIN32)
    set_tests_properties(
        OperationalScripts.RenderFailuresAndMissingOutputsPropagate PROPERTIES TIMEOUT 180)
endif()

# The required Vulkan runtime profile is intentionally opt-in for portable
# source builds and mandatory for the Linux operational CI profile. Unlike
# device-dependent unit tests, it never self-skips: absence of a device,
# kernels, or a successful governed dispatch is a hard failure.
if(SIRIUS_REQUIRE_VULKAN_RUNTIME)
    add_test(
        NAME OperationalEvidence.RequiredProfileRejectsGoogleTestSkip
        COMMAND "${CMAKE_COMMAND}"
            -DSIRIUS_BACKEND_TESTS=$<TARGET_FILE:sirius_backend_tests>
            -P "${CMAKE_CURRENT_SOURCE_DIR}/operational/required_skip_rejection.cmake")
    set_tests_properties(
        OperationalEvidence.RequiredProfileRejectsGoogleTestSkip
        PROPERTIES
            LABELS "Mandatory;Operational"
            TIMEOUT 30)

    add_test(
        NAME OperationalVulkan.RequiredRuntimeDispatch
        COMMAND "${CMAKE_COMMAND}"
            -DSIRIUS_RENDER_TESTS=$<TARGET_FILE:sirius_render_tests>
            -P "${CMAKE_CURRENT_SOURCE_DIR}/operational/vulkan_runtime_profile.cmake")
    set_tests_properties(
        OperationalVulkan.RequiredRuntimeDispatch
        PROPERTIES
            LABELS "Mandatory;Operational"
            RUN_SERIAL TRUE
            # Bound cold translation plus the complete governed 128x128 render.
            # This deadline is an acceptance limit, not a performance claim.
            TIMEOUT 300)

    add_test(
        NAME OperationalP1.NearExtremalBurnIn
        COMMAND "${CMAKE_COMMAND}"
            -DSIRIUS_RENDER_TESTS=$<TARGET_FILE:sirius_render_tests>
            -P "${CMAKE_CURRENT_SOURCE_DIR}/operational/p1_burn_in.cmake")
    set_tests_properties(
        OperationalP1.NearExtremalBurnIn
        PROPERTIES
            LABELS "Mandatory;Operational;Stability"
            RUN_SERIAL TRUE
            # Repeated CPU and retained physical classifications include cold
            # driver translation. Bound liveness without reducing the prescribed
            # repetitions, classifier points or numerical/work criteria.
            TIMEOUT 28800)
endif()

# The opt-in Python accelerator must match the host interpreter's architecture.
# An instrumented shared object cannot be loaded in an ordinary Python process.
if(NOT CMAKE_CROSSCOMPILING AND SIRIUS_SANITIZERS STREQUAL "none")
    add_custom_target(sirius_blend_check
        COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/operational/sequence_blend_test.py"
            "$<TARGET_FILE:sirius_blend>"
        DEPENDS sirius_blend
        VERBATIM)
endif()
