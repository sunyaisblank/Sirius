# Build the native product without dispatching a renderer or a test runner.
[CmdletBinding()]
param()

$ErrorActionPreference = 'Stop'
$originalPath = $env:Path
$originalSdk = $env:VULKAN_SDK
Push-Location (Split-Path -Parent $PSScriptRoot)
try {
    # Existing terminals may predate installation of CMake and the Vulkan SDK.
    foreach ($scope in 'Machine', 'User') {
        $env:Path += ';' + [Environment]::GetEnvironmentVariable('Path', $scope)
        if (!$originalSdk) {
            $sdk = [Environment]::GetEnvironmentVariable('VULKAN_SDK', $scope)
            if ($sdk) { $env:VULKAN_SDK = $sdk }
        }
    }
    if (!$env:VULKAN_SDK) { throw 'Set VULKAN_SDK to the native Windows SDK directory.' }
    $env:Path = (Join-Path $env:VULKAN_SDK 'Bin') + ';' + $env:Path
    $cmake = (Get-Command cmake.exe -CommandType Application).Source
    & $cmake --preset windows-msvc -DSIRIUS_REQUIRE_VULKAN_RUNTIME=ON
    if ($LASTEXITCODE) { exit $LASTEXITCODE }
    & $cmake --build --preset windows-msvc --target sirius --parallel 2
    if ($LASTEXITCODE) { exit $LASTEXITCODE }

    $product = 'bin/windows-msvc/src/sirius/app/Release'
    Get-FileHash -LiteralPath "$product/sirius.exe" -Algorithm SHA256
    foreach ($name in 'trace.spv', 'trace_fp32comp.spv', 'trace_fp64.spv') {
        $built = Get-FileHash -LiteralPath "bin/windows-msvc/kernels/$name"
        $staged = Get-FileHash -LiteralPath "$product/resources/kernels/$name"
        if ($built.Hash -ne $staged.Hash) { throw "Stale Vulkan kernel $name" }
        $staged
    }
} finally {
    Pop-Location
    $env:Path = $originalPath
    $env:VULKAN_SDK = $originalSdk
}
