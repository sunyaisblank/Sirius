# Single authority for fetched dependency pins. FetchContent honours the first
# declaration per name, so pins live here and nowhere else.

include(FetchContent)

FetchContent_Declare(ftxui
    URL https://codeload.github.com/ArthurSonzogni/FTXUI/tar.gz/cdf28903a7781f97ba94d30b79c3a4b0c97ccce7 # v5.0.0
    URL_HASH SHA256=945f607275b773826e1fb19e349f59d03bda38c4cd7cedc693013d77233a65a6
    TLS_VERIFY TRUE
)
set(FTXUI_BUILD_DOCS OFF CACHE BOOL "" FORCE)
set(FTXUI_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(FTXUI_ENABLE_INSTALL OFF CACHE BOOL "" FORCE)

FetchContent_Declare(json
    URL https://codeload.github.com/nlohmann/json/tar.gz/9cca280a4d0ccf0c08f47a99aa71d1b0e52f8d03 # v3.11.3
    URL_HASH SHA256=0dbc5e40a01ff142e7e68c03e85247a4dcede2f592d12d3677dee3664d17975a
    TLS_VERIFY TRUE
)
set(JSON_BuildTests OFF CACHE INTERNAL "")

FetchContent_Declare(googletest
    URL https://codeload.github.com/google/googletest/tar.gz/f8d7d77c06936315286eb55f8de22cd23c188571 # v1.14.0
    URL_HASH SHA256=7ff5db23de232a39cbb5c9f5143c355885e30ac596161a6b9fc50c4538bfbf01
    TLS_VERIFY TRUE
)
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)

FetchContent_MakeAvailable(ftxui json)
