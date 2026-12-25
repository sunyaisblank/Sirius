# Render suite: every render-capable CLI/viewer case, CPU tracer, output writers,
# film pipeline, spectral emission, and the session-level end-to-end probe.
# Links sirius_app_lib for command/viewer execution and sirius_render for the
# lower render boundaries. The vendored headers are included by the round-trip
# decode side of the writer tests and the probe, so this target carries the
# lib/stb and lib/tinyexr include paths.

add_executable(sirius_render_tests
    alcubierre_acceptance_test.cpp
    app_render_execution_test.cpp
    geodesic_tracer_test.cpp
    exr_writer_test.cpp
    png_writer_test.cpp
    film_pipeline_test.cpp
    spectral_emission_test.cpp
    render_session_probe_test.cpp
    tile_scheduler_test.cpp
    progress_tracker_test.cpp
    render_evidence_test.cpp
    memory_governor_test.cpp
    dispatch_governor_test.cpp
    vulkan_render_test.cpp
    ray_bundle_test.cpp
    starfield_point_test.cpp
    point_source_detector_test.cpp
    point_source_detector_physics_test.cpp
    ray_work_queue_test.cpp
    doppler_toggle_test.cpp
    camera_aberration_test.cpp
    pixel_sampling_test.cpp
    shadow_boundary_test.cpp
)

target_link_libraries(sirius_render_tests PRIVATE sirius_render sirius_app_lib ${sirius_test_main})

if(SIRIUS_REQUIRE_VULKAN_RUNTIME)
    target_compile_definitions(sirius_render_tests
        PRIVATE SIRIUS_TEST_REQUIRE_VULKAN_RUNTIME=1)
endif()

# Decode-side headers (stbi_load, LoadEXR); the implementations are provided by
# sirius_render, so the tests need declarations only.
target_include_directories(sirius_render_tests PRIVATE
    "${CMAKE_SOURCE_DIR}/tests"
    "${CMAKE_SOURCE_DIR}/lib/stb"
    "${CMAKE_SOURCE_DIR}/lib/tinyexr"
)

sirius_configure_target(sirius_render_tests CONTRACT_MODE 2)

if(TARGET sirius)
    # Session-level tests consume the exact executable-adjacent runtime volume
    # in every alignment mode. This keeps strict resource locking active rather
    # than substituting a development-only environment-selected tree.
    add_dependencies(sirius_render_tests sirius)
    set_target_properties(sirius_render_tests PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY "$<TARGET_FILE_DIR:sirius>")
endif()

# The marker declares configured kernels; readers use their executable volume.
# Missing staged inputs fail rather than searching an obsolete build directory.
if(TARGET sirius_kernels)
    target_compile_definitions(sirius_render_tests
        PRIVATE SIRIUS_TEST_HAS_KERNELS=1)
    add_dependencies(sirius_render_tests sirius_kernels)
endif()

# These two E2 witnesses are CPU-only and write no shared outputs. Discover
# them without the device lock so they can run alongside the Vulkan witnesses.
set(sirius_cpu_polarisation_tests
    GeodesicTracerTest.LiveDiskCrossingCarriesTransportedPhysicalStokesOrientation
    RenderSessionProbe.CpuPolarisationModeConsumesTransportedDiskStokes)
list(JOIN sirius_cpu_polarisation_tests ":" sirius_cpu_polarisation_filter)

gtest_discover_tests(
    sirius_render_tests
    TEST_FILTER "*-${sirius_cpu_polarisation_filter}"
    PROPERTIES
        RESOURCE_LOCK sirius_vulkan_device
        LABELS "Correctness")

gtest_discover_tests(
    sirius_render_tests
    TEST_FILTER "${sirius_cpu_polarisation_filter}"
    PROPERTIES
        LABELS "Correctness")
