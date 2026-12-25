# === Install and packaging ===
if(TARGET sirius)
    if(APPLE AND TARGET sirius_backend)
        # A strict install verifies the exact bytes tested in the build tree.
        # Resolve the system-installed Vulkan loader without rewriting the CLI.
        set_property(TARGET sirius PROPERTY BUILD_WITH_INSTALL_RPATH TRUE)
        set_property(TARGET sirius APPEND PROPERTY INSTALL_RPATH
            "/usr/local/lib" "/opt/homebrew/lib")
    endif()
    install(TARGETS sirius RUNTIME DESTINATION bin)
    install(FILES assets/Starfield.png assets/Starfield.CREDIT.md
        DESTINATION share/sirius/assets)
    install(FILES LICENSE THIRD_PARTY_NOTICES.md DESTINATION .)
    # Resume and video. render-sequence.py finds bin/sirius from this location.
    install(FILES
        scripts/assemble-sequence.py
        scripts/operator_process.py
        scripts/render-sequence.py
        scripts/sequence_edit.py
        scripts/sequence_transition.py
        scripts/spherical_video.py
        DESTINATION share/sirius/scripts)
    install(FILES tests/operating_model.json DESTINATION share/sirius/model)
    install(FILES "${SIRIUS_ALIGNMENT_RECEIPT}"
        DESTINATION share/sirius/model)
    if(NOT SIRIUS_ALIGNMENT_MODE STREQUAL "development")
        install(FILES "${SIRIUS_MANDATORY_GATE_STAMP}"
            DESTINATION share/sirius/model)
    endif()
    if(SIRIUS_INSTALL_HAS_VIEWER)
        install(FILES
            src/sirius/app/viewer/shaders/RDSD003A.vert
            src/sirius/app/viewer/shaders/RDSD003A.frag
            DESTINATION share/sirius/shaders)
    endif()
    if(SIRIUS_PACKAGED_SOFTWARE_DRIVER)
        install(FILES "${SIRIUS_PACKAGED_SOFTWARE_DRIVER}"
            DESTINATION "share/sirius/${SIRIUS_PACKAGED_SOFTWARE_SUBDIR}"
            RENAME libvulkan_lvp.so)
        set(SIRIUS_INSTALL_HAS_PACKAGED_SOFTWARE TRUE)
    endif()
    if(TARGET sirius_kernels)
        install(FILES
            "${SIRIUS_KERNEL_BINARY_DIR}/trace.spv"
            "${SIRIUS_KERNEL_BINARY_DIR}/trace_fp32comp.spv"
            "${SIRIUS_KERNEL_BINARY_DIR}/trace_fp64.spv"
            DESTINATION share/sirius/kernels)
        set(SIRIUS_INSTALL_HAS_VULKAN TRUE)
    else()
        set(SIRIUS_INSTALL_HAS_VULKAN FALSE)
    endif()
    configure_file(
        cmake/verify_sirius_install.cmake.in
        "${CMAKE_CURRENT_BINARY_DIR}/verify_sirius_install.cmake"
        @ONLY)
    install(SCRIPT "${CMAKE_CURRENT_BINARY_DIR}/verify_sirius_install.cmake")
endif()

if(SIRIUS_PREVIEW_PACKAGE)
    if(NOT WIN32 OR NOT TARGET sirius)
        message(FATAL_ERROR "SIRIUS_PREVIEW_PACKAGE builds the Windows preview ZIP only")
    endif()
    configure_file(cmake/preview_readme.txt.in
        "${CMAKE_CURRENT_BINARY_DIR}/preview/README.txt" @ONLY NEWLINE_STYLE CRLF)
    install(FILES "${CMAKE_CURRENT_BINARY_DIR}/preview/README.txt" DESTINATION .)
elseif(WIN32 AND TARGET sirius)
    configure_file(cmake/package_readme.txt.in
        "${CMAKE_CURRENT_BINARY_DIR}/package/README.txt" @ONLY NEWLINE_STYLE CRLF)
    install(FILES "${CMAKE_CURRENT_BINARY_DIR}/package/README.txt" DESTINATION .)
endif()

# No package ships the Microsoft runtime DLLs: they stop counting as GPL System
# Libraries when distributed with the program. The package README links to
# Microsoft's redistributable instead.

if(WIN32)
    set(CPACK_GENERATOR ZIP)
endif()
set(CPACK_PACKAGE_NAME "sirius")
set(CPACK_PACKAGE_VENDOR "Sirius")
set(CPACK_PACKAGE_DESCRIPTION_SUMMARY "General-relativistic ray tracing engine")
set(CPACK_PACKAGE_VERSION ${PROJECT_VERSION})
if(SIRIUS_PREVIEW_PACKAGE)
    # Added after every other install rule so it inspects the complete volume.
    configure_file(cmake/verify_sirius_preview.cmake.in
        "${CMAKE_CURRENT_BINARY_DIR}/verify_sirius_preview.cmake" @ONLY)
    install(SCRIPT "${CMAKE_CURRENT_BINARY_DIR}/verify_sirius_preview.cmake")
    string(SUBSTRING "${SIRIUS_SOURCE_REVISION}" 0 12 _sirius_preview_revision)
    set(CPACK_PACKAGE_FILE_NAME
        "sirius-${PROJECT_VERSION}-preview-not-fully-qualified-windows-x64-${_sirius_preview_revision}")
    set(CPACK_PACKAGE_DESCRIPTION_SUMMARY "Sirius preview, not fully qualified")
    include(CPack)
elseif(SIRIUS_ALIGNMENT_MODE STREQUAL "release")
    include(CPack)
else()
    message(STATUS
        "Release packaging: DISABLED (configure SIRIUS_ALIGNMENT_MODE=release "
        "with the complete attestation set)")
endif()
