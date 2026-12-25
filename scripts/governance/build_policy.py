"""Immutable inputs, CI execution boundaries and qualification source identity."""

from __future__ import annotations

import ast
import re

from .common import ROOT


GIT_ATTRIBUTES = ROOT / ".gitattributes"
FULL_REVISION = re.compile(r"[0-9a-f]{40}")
REMOTE_ACTION = re.compile(r"^\s*-\s+uses:\s+([^@\s]+)@([^\s#]+)", re.MULTILINE)
FETCHCONTENT_DECLARATION = re.compile(r"\bFetchContent_Declare\s*\(\s*(\w+)\b([^)]*)\)", re.I)
FETCHCONTENT_ARCHIVE = re.compile(
    r"https://codeload\.github\.com/[\w.-]+/[\w.-]+/tar\.gz/[0-9a-f]{40}"
)
STRICT_TEST_VOLUME_TARGETS = {
    ROOT / "tests" / "app" / "CMakeLists.txt": "sirius_app_tests",
    ROOT / "tests" / "render" / "CMakeLists.txt": "sirius_render_tests",
}
FULL_QUALIFICATION_JOBS = (
    "linux-gate",
    "linux-sanitizers",
    "windows-build",
)
NON_RENDER_INTEGRATION_JOBS = (
    "integration-no-render",
    "integration-windows-no-render",
)
INTEGRATION_CONTROLS = (
    "OperationalEvidence.SourceAndIdealGovernanceRejectUncoveredClaims",
    "OperationalBuildPolicy.ReleaseCannotWeakenGates",
    "OperationalBuildGate.ReleaseInstallRequiresExactPassedEstate",
    "OperationalAttestation.FalseExternalEvidenceIsRejected",
    "OperationalAttestation.PreflightAndNativeRuntimeRejectFalseHostDevice",
    "OperationalAlignment.IncompleteOrAmbiguousAttestationSetIsRejected",
    "OperationalAlignment.InstalledReceiptTamperingBlocksReadiness",
    "AlignmentAuthority.CompiledReceiptMatchesTheStagedRuntimeAuthority",
    "BuildGateAuthority.ReleaseReceiptBindsEveryInstalledProductAtInitialisation",
)
INTEGRATION_TARGETS = (
    "SiriusAlignmentGate",
    "SiriusSourceGovernance",
    "sirius",
    "sirius_base_tests",
    "sirius_core_tests",
    "sirius_oracle_tests",
    "sirius_backend_tests",
    "sirius_app_tests",
    "sirius_render_tests",
)


def authority_checkout_errors(
    payload: bytes, attributes: str, attribute_source: str,
) -> list[str]:
    """Require one checkout-byte identity for the compiled model authority."""
    errors: list[str] = []
    parsed: dict[str, str] = {}
    for line in attributes.splitlines():
        parts = line.rsplit(": ", 2)
        if len(parts) == 3:
            parsed[parts[1]] = parts[2]
    if parsed.get("text") != "set" or parsed.get("eol") != "lf":
        errors.append("operating model checkout is not pinned to text eol=lf")
    if re.search(
        r"^/tests/operating_model\.json[ \t]+text[ \t]+eol=lf[ \t]*$",
        attribute_source,
        re.MULTILINE,
    ) is None:
        errors.append("repository does not own the operating-model LF attribute")
    if not payload.endswith(b"\n") or b"\r" in payload:
        errors.append("operating model is not canonical LF-terminated bytes")
    try:
        payload.decode("utf-8")
    except UnicodeDecodeError:
        errors.append("operating model is not canonical UTF-8")
    return errors


def verify_authority_checkout_policy() -> None:
    valid = (
        "tests/operating_model.json: text: set\n"
        "tests/operating_model.json: eol: lf\n"
    )
    source = "/tests/operating_model.json text eol=lf\n"
    if authority_checkout_errors(b"{}\n", valid, source):
        raise RuntimeError("authority checkout policy rejected canonical model bytes")
    if not authority_checkout_errors(b"{}\r\n", valid, source):
        raise RuntimeError("authority checkout policy accepted CRLF model bytes")
    if not authority_checkout_errors(b"{}", valid, source):
        raise RuntimeError("authority checkout policy accepted unterminated model bytes")
    if not authority_checkout_errors(b"\xff\n", valid, source):
        raise RuntimeError("authority checkout policy accepted non-UTF-8 model bytes")
    if not authority_checkout_errors(
        b"{}\n", valid.replace("lf", "unspecified"), source
    ):
        raise RuntimeError("authority checkout policy accepted unspecified line endings")
    if not authority_checkout_errors(b"{}\n", valid, ""):
        raise RuntimeError("authority checkout policy accepted an external-only attribute")


def attestation_source_authority_errors(source: str) -> list[str]:
    """Keep standalone and producer verification bound to one selected checkout."""
    errors: list[str] = []
    required_markers = {
        "selected-root model hashing":
            "def source_operating_model_sha256(source_root=ROOT)",
        "clean Git source inspection":
            "expected_source_revision = inspect_build_source(source_root)",
        "selected-root model forwarding":
            "source_operating_model_sha256(source_root)",
        "stable source reinspection":
            "inspect_build_source(source_root, expected_source_revision)",
        "standalone CLI source forwarding":
            "verify_path(args.attestation, args.source_root or ROOT)",
        "native producer source forwarding":
            "verify_document_against_source(document, args.output, args.source_root)",
    }
    for label, marker in required_markers.items():
        if marker not in source:
            errors.append(f"attestation verifier omits {label}")
    return errors


def verify_attestation_source_authority_policy() -> None:
    source = (ROOT / "scripts" / "verify-attestation.py").read_text(encoding="utf-8")
    if attestation_source_authority_errors(source):
        raise RuntimeError("attestation source-authority policy rejected the live verifier")
    detached_cli = source.replace(
        "verify_path(args.attestation, args.source_root or ROOT)",
        "verify_path(args.attestation)",
    )
    if not attestation_source_authority_errors(detached_cli):
        raise RuntimeError("attestation policy accepted an inert --source-root argument")
    detached_model = source.replace(
        "source_operating_model_sha256(source_root)",
        "source_operating_model_sha256()",
    )
    if not attestation_source_authority_errors(detached_model):
        raise RuntimeError("attestation policy accepted verifier-checkout model substitution")


def immutable_input_errors(workflow: str, dependencies: str) -> list[str]:
    errors: list[str] = []
    for action, revision in REMOTE_ACTION.findall(workflow):
        if action.startswith("./"):
            continue
        if FULL_REVISION.fullmatch(revision) is None:
            errors.append(f"remote action {action} is not pinned to a full commit")

    declarations = FETCHCONTENT_DECLARATION.findall(dependencies)
    if not declarations:
        errors.append("no pinned FetchContent declarations were found")
    for name, declaration in declarations:
        urls = re.findall(r"^\s*URL\s+([^\s#]+)", declaration, re.MULTILINE)
        hashes = re.findall(r"^\s*URL_HASH\s+([^\s#]+)", declaration, re.MULTILINE)
        if len(urls) != 1 or FETCHCONTENT_ARCHIVE.fullmatch(urls[0]) is None:
            errors.append(f"FetchContent input {name} does not use a full-commit source archive")
        if len(hashes) != 1 or re.fullmatch(r"SHA256=[0-9a-f]{64}", hashes[0]) is None:
            errors.append(f"FetchContent input {name} has no unique archive SHA-256")
        if re.search(r"^\s*(?:GIT|SVN|HG|CVS)_REPOSITORY\b", declaration, re.MULTILINE):
            errors.append(f"FetchContent input {name} also declares a repository checkout")

    if "releases/latest" in workflow or "/download/latest/" in workflow:
        errors.append("CI downloads an asset through a mutable latest-release route")
    if re.search(r"--output\s+['\"]?slang\.tgz", workflow):
        errors.append("CI downloads Slang into the qualification source tree")
    if re.search(r"install_(?:swiftshader|lavapipe):\s*true", workflow):
        errors.append("CI delegates a qualification rasterizer to mutable latest selection")

    shell_downloads = workflow.count("curl --fail --location")
    shell_hash_checks = workflow.count("sha256sum --check -")
    if shell_hash_checks < shell_downloads:
        errors.append("a CI shell download has no checked-in SHA-256 verification")
    powershell_downloads = workflow.count("Invoke-WebRequest")
    powershell_hash_checks = workflow.count("Get-FileHash -Algorithm SHA256")
    if powershell_hash_checks < powershell_downloads:
        errors.append("a CI PowerShell download has no checked-in SHA-256 verification")
    return errors


def workflow_job(workflow: str, name: str) -> str | None:
    match = re.search(
        rf"^  {re.escape(name)}:\s*\n(.*?)(?=^  [A-Za-z0-9_-]+:\s*\n|\Z)",
        workflow,
        re.MULTILINE | re.DOTALL,
    )
    return None if match is None else match.group(1)


INTEGRATION_CONDITION = (
    "github.event_name == 'pull_request' || "
    "(github.event_name == 'workflow_dispatch' && inputs.windows_qualification_only != true)"
)
FULL_QUALIFICATION_CONDITION = (
    "github.event_name == 'push' || "
    "(github.event_name == 'workflow_dispatch' && inputs.full_qualification == true "
    "&& inputs.windows_qualification_only != true)"
)
WINDOWS_QUALIFICATION_CONDITION = (
    "github.event_name == 'push' || (github.event_name == 'workflow_dispatch' "
    "&& (inputs.windows_qualification_only == true || inputs.full_qualification == true))"
)
NATIVE_QUALIFICATION_CONDITIONS = {
    "windows-build": WINDOWS_QUALIFICATION_CONDITION,
}
# Dispatch-only build volumes are diagnostic inputs, separate from attestations.
WINDOWS_DIAGNOSTIC_BUILD_STAGE = r"""      - name: Stage diagnostic Windows build products
        if: github.event_name == 'workflow_dispatch'
        shell: pwsh
        run: |
          $ErrorActionPreference = "Stop"
          $revision = (git rev-parse HEAD).Trim()
          if ($LASTEXITCODE -ne 0 -or $revision -ne $env:GITHUB_SHA -or (git status --porcelain)) { throw "diagnostic source identity mismatch" }
          $alignment = "bin/windows-msvc/generated/sirius/alignment_receipt.json"
          if ((Get-Content -Raw $alignment | ConvertFrom-Json).source_revision -ne $revision) { throw "diagnostic alignment revision mismatch" }
          $volumes = @("bin/windows-msvc/src/sirius/app/Release", "bin/windows-msvc/tests/backend/Release")
          $executables = @("sirius.exe", "sirius_backend_tests.exe")
          $loader = Get-Item -LiteralPath (Join-Path $env:VULKAN_SDK "runtime/x64/vulkan-1.dll")
          $cache = Get-Content -Raw "bin/windows-msvc/CMakeCache.txt"
          if ($cache -notmatch '(?m)^BUILD_SHARED_LIBS:BOOL=OFF\r?$') { throw "diagnostic volumes require the existing static-library topology" }
          if ($cache -match '(?m)^GLFW_LIBRARY_TYPE:STRING=(?!STATIC\r?$)[^\r\n]+') { throw "diagnostic GLFW DLL topology is not represented" }
          $instance = [regex]::Match($cache, '(?m)^CMAKE_GENERATOR_INSTANCE:[^=]+=(.+)$')
          if (-not $instance.Success) { throw "selected Visual Studio instance is absent" }
          $compiler = @(Get-ChildItem -Path "bin/windows-msvc/CMakeFiles/*/CMakeCXXCompiler.cmake" -File)
          if ($compiler.Count -ne 1) { throw "selected C++ compiler metadata is ambiguous" }
          $compilerVersion = [regex]::Match((Get-Content -Raw $compiler[0].FullName), 'set\(CMAKE_CXX_COMPILER_VERSION "(19\.(\d+)\.[^"]+)"\)')
          if (-not $compilerVersion.Success) { throw "selected MSVC compiler version is absent" }
          $redistVersionFile = Join-Path ($instance.Groups[1].Value.Trim()) "VC/Auxiliary/Build/Microsoft.VCRedistVersion.default.txt"
          $redistVersion = (Get-Content -Raw $redistVersionFile).Trim()
          if ($redistVersion -notmatch ('^14\.' + $compilerVersion.Groups[2].Value + '\.')) { throw "selected MSVC and release CRT versions do not match" }
          $crtDirectory = Join-Path ($instance.Groups[1].Value.Trim()) "VC/Redist/MSVC/$redistVersion/x64/Microsoft.VC143.CRT"
          $crtNames = @("concrt140.dll", "msvcp140.dll", "msvcp140_1.dll", "msvcp140_2.dll", "msvcp140_atomic_wait.dll", "msvcp140_codecvt_ids.dll", "vcruntime140.dll", "vcruntime140_1.dll", "Microsoft.VC143.CRT.manifest")
          $crt = @($crtNames | ForEach-Object { $path = Join-Path $crtDirectory $_; if (Test-Path -LiteralPath $path -PathType Leaf) { Get-Item -LiteralPath $path } })
          foreach ($name in @("msvcp140.dll", "vcruntime140.dll", "vcruntime140_1.dll")) {
            if ($name -notin $crt.Name) { throw "selected release CRT missing: $name" }
          }
          $files = @{}
          $origins = @{}
          foreach ($dll in @($loader) + @($crt)) { $origins[$dll.Name] = $dll.FullName }
          for ($index = 0; $index -lt $volumes.Count; $index++) {
            $volume = $volumes[$index]
            foreach ($dll in @($loader) + @($crt)) { Copy-Item -LiteralPath $dll.FullName -Destination $volume -Force }
            $payload = @(Get-Item -LiteralPath (Join-Path $volume $executables[$index]))
            if ($index -eq 0) {
              $payload += @(Get-Item -LiteralPath (Join-Path $volume "sirius_render_tests.exe"))
            }
            $payload += @(Get-ChildItem -Path "$volume/*.dll", "$volume/*.manifest" -File -Force)
            $payload += @(Get-ChildItem -LiteralPath "$volume/resources" -Recurse -File -Force)
            foreach ($file in $payload) {
              $relative = [IO.Path]::GetRelativePath($PWD.Path, $file.FullName).Replace('\', '/')
              $files[$relative] = @{ bytes = $file.Length; sha256 = (Get-FileHash -Algorithm SHA256 -LiteralPath $file.FullName).Hash.ToLowerInvariant() }
            }
          }
          $compilerCopy = "bin/windows-msvc/generated/sirius/windows-diagnostic-CMakeCXXCompiler.cmake"
          Copy-Item -LiteralPath $compiler[0].FullName -Destination $compilerCopy
          foreach ($path in @($alignment, "bin/windows-msvc/CMakeCache.txt", $compilerCopy)) {
            $file = Get-Item -LiteralPath $path
            $files[$path] = @{ bytes = $file.Length; sha256 = (Get-FileHash -Algorithm SHA256 -LiteralPath $path).Hash.ToLowerInvariant() }
          }
          $registrationRoot = "bin/windows-msvc/generated/sirius/windows-mandatory-registration"
          if (Test-Path -LiteralPath $registrationRoot) { throw "registration export already exists" }
          $registrationFiles = @(Get-ChildItem -LiteralPath "bin/windows-msvc" -Recurse -File | Where-Object {
            $_.Name -in @("CTestTestfile.cmake", "cmake_install.cmake") -or $_.Name -match '_(tests|include)(-[^.]+)?\.cmake$'
          })
          foreach ($target in @("base", "core", "oracle", "backend", "app", "render")) {
            foreach ($kind in @("tests", "include")) {
              if (@($registrationFiles | Where-Object { $_.Name -match "^sirius_${target}_tests\[\d+\]_${kind}\.cmake$" }).Count -ne 1) {
                throw "configured GoogleTest discovery is incomplete: $target/$kind"
              }
            }
          }
          $registrationFiles += @(Get-Item -LiteralPath @(
            "bin/windows-msvc/CTestTestfile.cmake", "bin/windows-msvc/cmake_install.cmake",
            "bin/windows-msvc/tests/evidence_governance.cmake",
            "bin/windows-msvc/tests/alignment_receipt_integrity.cmake",
            "bin/windows-msvc/tests/volume_initialization.cmake",
            "bin/windows-msvc/verify_sirius_install.cmake",
            "bin/windows-msvc/tests/source-governance-ctest.json",
            "tests/operational/required_skip_rejection.cmake",
            "tests/operational/vulkan_runtime_profile.cmake", "tests/operational/p1_burn_in.cmake"))
          $configuredRoots = @{}
          foreach ($key in @("CMAKE_HOME_DIRECTORY", "CMAKE_CACHEFILE_DIR", "CMAKE_COMMAND", "CMAKE_CTEST_COMMAND", "CMAKE_ROOT", "_Python3_EXECUTABLE")) {
            $entry = [regex]::Match($cache, "(?m)^${key}:[^=]+=(.+?)\r?$")
            if (-not $entry.Success) { throw "configured root/tool is absent: $key" }
            $configuredRoots[$key] = $entry.Groups[1].Value
          }
          if ([IO.Path]::GetFullPath($configuredRoots.CMAKE_HOME_DIRECTORY) -ne $PWD.Path -or
              [IO.Path]::GetFullPath($configuredRoots.CMAKE_CACHEFILE_DIR) -ne (Resolve-Path "bin/windows-msvc").Path) {
            throw "configured registration roots differ from the exported checkout/build"
          }
          $configuredTools = @{}
          foreach ($key in @("CMAKE_COMMAND", "CMAKE_CTEST_COMMAND", "_Python3_EXECUTABLE")) {
            $tool = Get-Item -LiteralPath $configuredRoots[$key]
            $configuredTools[$key] = @{ path = $tool.FullName; bytes = $tool.Length; sha256 = (Get-FileHash -Algorithm SHA256 -LiteralPath $tool.FullName).Hash.ToLowerInvariant() }
          }
          $registration = @{ schema = "sirius-windows-configured-mandatory-registration-v1"; source_revision = $revision; configuration = "Release"; configured_roots = $configuredRoots; configured_tools = $configuredTools; files = @{}; execution_claimed = $false; scope = "Unmodified configured registration/install recipes and the preceding governance inventory; no Mandatory execution, qualification, or tool substitution admission." }
          foreach ($file in @($registrationFiles | Sort-Object -Property FullName -Unique)) {
            $relative = [IO.Path]::GetRelativePath($PWD.Path, $file.FullName).Replace('\', '/')
            $destination = "$registrationRoot/$relative"
            New-Item -ItemType Directory -Path (Split-Path -Parent $destination) -Force | Out-Null
            Copy-Item -LiteralPath $file.FullName -Destination $destination
            $identity = @{ bytes = $file.Length; sha256 = (Get-FileHash -Algorithm SHA256 -LiteralPath $file.FullName).Hash.ToLowerInvariant() }
            if ((Get-FileHash -Algorithm SHA256 -LiteralPath $destination).Hash.ToLowerInvariant() -ne $identity.sha256) { throw "registration copy changed: $relative" }
            $files[$destination] = $identity
            $registration.files[$relative] = @{ source_path = $file.FullName; artifact_path = $destination; bytes = $identity.bytes; sha256 = $identity.sha256 }
          }
          $registrationMetadata = "$registrationRoot/registration-metadata.json"
          [IO.File]::WriteAllText((Join-Path $PWD.Path $registrationMetadata), ($registration | ConvertTo-Json -Depth 8) + "`n", [Text.UTF8Encoding]::new($false))
          $metadataFile = Get-Item -LiteralPath $registrationMetadata
          $files[$registrationMetadata] = @{ bytes = $metadataFile.Length; sha256 = (Get-FileHash -Algorithm SHA256 -LiteralPath $registrationMetadata).Hash.ToLowerInvariant() }
          $record = @{ schema = "sirius-windows-diagnostic-build-products-v1"; source_revision = $revision; repository = $env:GITHUB_REPOSITORY; run_id = $env:GITHUB_RUN_ID; run_attempt = $env:GITHUB_RUN_ATTEMPT; msvc_version = $compilerVersion.Groups[1].Value; release_crt_version = $redistVersion; runtime_dll_origins = $origins; files = $files; diagnostic_build_only = $true; qualification_claimed = $false; scope = "Strict compiled CLI/backend-test/render-test volumes and configured CTest/install recipes only; no native runtime, rendering, UI, scientific, release or native-build attestation claim. Windows OS/UCRT and the physical graphics driver remain host dependencies." }
          $output = "bin/windows-msvc/generated/sirius/windows-diagnostic-build-products.json"
          [IO.File]::WriteAllText((Join-Path $PWD.Path $output), ($record | ConvertTo-Json -Depth 8) + "`n", [Text.UTF8Encoding]::new($false))
"""
WINDOWS_DIAGNOSTIC_BUILD_UPLOAD = r"""      - name: Preserve diagnostic Windows build products
        if: github.event_name == 'workflow_dispatch'
        uses: actions/upload-artifact@043fb46d1a93c77aae656e7c1c64a875d1fc6a0a # v7
        with:
          name: sirius-windows-diagnostic-build-products
          path: |
            bin/windows-msvc/src/sirius/app/Release/sirius.exe
            bin/windows-msvc/src/sirius/app/Release/sirius_render_tests.exe
            bin/windows-msvc/src/sirius/app/Release/*.dll
            bin/windows-msvc/src/sirius/app/Release/*.manifest
            bin/windows-msvc/src/sirius/app/Release/resources
            bin/windows-msvc/tests/backend/Release/sirius_backend_tests.exe
            bin/windows-msvc/tests/backend/Release/*.dll
            bin/windows-msvc/tests/backend/Release/*.manifest
            bin/windows-msvc/tests/backend/Release/resources
            bin/windows-msvc/generated/sirius/alignment_receipt.json
            bin/windows-msvc/CMakeCache.txt
            bin/windows-msvc/generated/sirius/windows-diagnostic-CMakeCXXCompiler.cmake
            bin/windows-msvc/generated/sirius/windows-diagnostic-build-products.json
            bin/windows-msvc/generated/sirius/windows-mandatory-registration
          include-hidden-files: true
          if-no-files-found: error
"""

GATE_DIAGNOSTIC_PATHS = (
    "bin/**/generated/sirius/*gate*.json",
    "bin/**/generated/sirius/*gate*.xml",
    "bin/**/generated/sirius/*gate*.log",
    "bin/**/Testing/Temporary/LastTest.log",
    "bin/**/Testing/Temporary/LastTestsFailed.log",
)
WINDOWS_VULKAN_PREFLIGHT_DIAGNOSTIC_PATHS = (
    "bin/windows-msvc/generated/sirius/windows_vulkan_preflight_inventory.json",
    "bin/windows-msvc/generated/sirius/windows_vulkan_preflight_identity.json",
    "bin/windows-msvc/generated/sirius/windows_vulkan_preflight.xml",
    "bin/windows-msvc/generated/sirius/windows_vulkan_preflight.log",
)
def workflow_steps(job: str) -> list[str]:
    """Read the repository's fixed block-step layout without accepting aliases."""
    return re.findall(r"^      - .*?(?=^      - |\Z)", job, re.MULTILINE | re.DOTALL)


def workflow_step_field(step: str, field: str) -> list[str]:
    # The first mapping field can appear beside the sequence marker.
    normalized = re.sub(r"^      - ", "        ", step, count=1)
    return re.findall(rf"^        {re.escape(field)}:\s*([^\n]*)$",
                      normalized, re.MULTILINE)


def gate_diagnostic_upload_valid(step: str, *, windows_preflight: bool = False) -> bool:
    # Keep diagnostics unable to publish an attestation or broaden their file
    # scope. Unknown fields/layouts fail closed rather than becoming exceptions.
    paths = GATE_DIAGNOSTIC_PATHS
    if windows_preflight:
        paths += WINDOWS_VULKAN_PREFLIGHT_DIAGNOSTIC_PATHS
    pattern = (
        r"\A      - name: Preserve gate diagnostics\n"
        r"        if: always\(\)\n"
        r"        uses: actions/upload-artifact@[0-9a-f]{40}(?: +#[^\n]*)?\n"
        r"        with:\n"
        r"          name: sirius-gate-diagnostics-\$\{\{ github\.job \}\}\n"
        r"          path: \|\n"
        + "".join(re.escape(f"            {path}\n") for path in paths)
        + r"          if-no-files-found: ignore\n\s*\Z"
    )
    return re.fullmatch(pattern, step) is not None


def default_off_boolean_input_valid(workflow: str, name: str) -> bool:
    header = workflow.split("\njobs:", 1)[0]
    dispatches = re.findall(
        r"^  workflow_dispatch:\n(.*?)(?=^  [A-Za-z0-9_-]+:|\Z)",
        header, re.MULTILINE | re.DOTALL,
    )
    if len(dispatches) != 1:
        return False
    inputs = re.findall(
        rf"^      {re.escape(name)}:\n(.*?)(?=^      [A-Za-z0-9_-]+:|\Z)",
        dispatches[0], re.MULTILINE | re.DOTALL,
    )
    return (len(inputs) == 1
            and re.findall(r"^        type: ([^\n]+)$", inputs[0], re.MULTILINE)
            == ["boolean"]
            and re.findall(r"^        default: ([^\n]+)$", inputs[0], re.MULTILINE)
            == ["false"]
            and re.findall(r"^    inputs:\s*$", dispatches[0], re.MULTILINE)
            == ["    inputs:"])


def integration_boundary_errors(workflow: str) -> list[str]:
    """Keep cheap integration proof distinct from promotable qualification."""
    errors: list[str] = []
    for name in ("full_qualification", "windows_qualification_only"):
        if not default_off_boolean_input_valid(workflow, name):
            errors.append(f"CI {name} dispatch must use a default-off boolean input")
    if re.search(r"^    runs-on: macos", workflow, re.MULTILINE):
        errors.append("release qualification covers Windows only; CI may not run a macOS job")
    for name in NON_RENDER_INTEGRATION_JOBS:
        integration = workflow_job(workflow, name)
        if integration is None:
            errors.append(f"CI has no non-render integration job: {name}")
            continue
        if re.findall(r"^    if: ([^\n]+)$", integration, re.MULTILINE) != [
            INTEGRATION_CONDITION
        ]:
            errors.append(f"non-render integration has an unsafe event boundary: {name}")
        if "-DSIRIUS_ALIGNMENT_MODE=qualification" not in integration:
            errors.append(f"non-render integration does not use strict topology: {name}")
        if "RunMandatoryTests" in integration or "ctest --preset" in integration:
            errors.append(f"non-render integration can execute the full estate: {name}")
        expected_builds = 1 if name == "integration-no-render" else 2
        if integration.count("cmake --build") != expected_builds or "--target" not in integration:
            errors.append(f"non-render integration can escape compile targets: {name}")
        if integration.count("ctest ") != 1 or "--no-tests=error" not in integration:
            errors.append(f"non-render integration lacks one fail-closed CTest: {name}")
        if "-R '^(" not in integration:
            errors.append(f"non-render integration does not bound CTest controls: {name}")
        if integration.count("mandatory_gate.json") != 2:
            errors.append(f"non-render integration does not prove non-promotion: {name}")
        records_build = integration.count("verify-attestation.py --record-build")
        uploads = integration.count("upload-artifact@")
        if name == "integration-no-render":
            if records_build or uploads or "RunNativeBuildEvidence" in integration:
                errors.append("Linux integration can publish an unrepresented build domain")
        else:
            expected_domain = "windows-native-build"
            steps = workflow_steps(integration)
            diagnostic_steps = [step for step in steps
                                if workflow_step_field(step, "name")
                                == ["Preserve gate diagnostics"]]
            product_steps = [step for step in steps if workflow_step_field(step, "name") in
                             (["Stage diagnostic Windows build products"],
                              ["Preserve diagnostic Windows build products"])]
            windows_products = name == "integration-windows-no-render"
            if windows_products:
                expected_products = [WINDOWS_DIAGNOSTIC_BUILD_STAGE, WINDOWS_DIAGNOSTIC_BUILD_UPLOAD]
                if ([step.rstrip() for step in product_steps]
                        != [step.rstrip() for step in expected_products]
                        or not (integration.find("ctest ") < integration.find(WINDOWS_DIAGNOSTIC_BUILD_STAGE)
                                < integration.find(WINDOWS_DIAGNOSTIC_BUILD_UPLOAD)
                                < integration.find("RunNativeBuildEvidence"))):
                    errors.append("Windows diagnostic products exceed their exact dispatch-only build scope")
            elif product_steps:
                errors.append("Windows diagnostic products escaped their Windows integration job")
            evidence_uploads = [step for step in steps
                                if "upload-artifact@" in step and step not in diagnostic_steps
                                and step not in product_steps]
            if (records_build != 1 or uploads != (3 if windows_products else 2) or len(evidence_uploads) != 1
                    or len(diagnostic_steps) != 1
                    or not gate_diagnostic_upload_valid(diagnostic_steps[0])):
                errors.append(f"native integration lacks one build evidence producer: {name}")
            promoters = [step for step in steps
                         if ("cmake --build" in step and "RunNativeBuildEvidence" in step)
                         or "verify-attestation.py --record-build" in step]
            promoters += evidence_uploads
            if (len(promoters) != 3 or any(
                workflow_step_field(step, "if")
                != ["github.event_name == 'workflow_dispatch'"] for step in promoters
            )):
                errors.append(
                    f"native build evidence is not dispatch-only inside integration: {name}"
                )
            platform = "windows"
            if (len(evidence_uploads) != 1
                    or re.findall(r"^          name: ([^\n]+)$", evidence_uploads[0],
                                  re.MULTILINE)
                    != [f"sirius-{platform}-native-attestation"]
                    or re.findall(r"^          path: ([^\n]+)$", evidence_uploads[0],
                                  re.MULTILINE) != [f"attestations/native-build/{platform}"]):
                errors.append(f"native build attestation upload has an unsafe scope: {name}")
            for marker in (
                "RunNativeBuildEvidence",
                "native_build_gate_junit.xml",
                "--native-build-gate",
                "--native-build-gate-log",
                expected_domain,
            ):
                if marker not in integration:
                    errors.append(f"native integration evidence omits {marker}: {name}")
        for target in INTEGRATION_TARGETS:
            if (
                re.search(
                    rf"(?<![A-Za-z0-9_]){re.escape(target)}(?![A-Za-z0-9_])",
                    integration,
                )
                is None
            ):
                errors.append(f"non-render integration {name} does not compile {target}")
        for control in INTEGRATION_CONTROLS:
            if control.replace(".", r"\.") not in integration:
                errors.append(f"non-render integration {name} omits control {control}")

    windows_integration = workflow_job(workflow, "integration-windows-no-render")
    if windows_integration is not None:
        for loader_marker in (
            "install_runtime: true",
            "cache: false",
            r"runtime\x64",
            "vulkan-1.dll",
            "$env:GITHUB_PATH",
        ):
            if loader_marker not in windows_integration:
                errors.append(
                    "Windows non-render integration cannot load linked Vulkan binaries: "
                    + loader_marker
                )
        for driver_marker in (
            "install_swiftshader: true",
            "install_lavapipe: true",
            "VK_DRIVER_FILES=",
            "vulkaninfo",
        ):
            if driver_marker in windows_integration:
                errors.append(
                    "Windows non-render integration can select or exercise a Vulkan driver: "
                    + driver_marker
                )

    for name in FULL_QUALIFICATION_JOBS:
        job = workflow_job(workflow, name)
        if job is None:
            errors.append(f"CI full qualification job is missing: {name}")
            continue
        condition = NATIVE_QUALIFICATION_CONDITIONS.get(name, FULL_QUALIFICATION_CONDITION)
        if re.findall(r"^    if: ([^\n]+)$", job, re.MULTILINE) != [condition]:
            errors.append(
                f"CI full qualification requires a push or explicit opted-in dispatch: {name}"
            )
        diagnostics = [step for step in workflow_steps(job)
                       if workflow_step_field(step, "name") == ["Preserve gate diagnostics"]]
        if len(diagnostics) != 1 or not gate_diagnostic_upload_valid(
            diagnostics[0], windows_preflight=name == "windows-build"
        ):
            errors.append(f"CI full qualification does not retain bounded gate diagnostics: {name}")
        if name == "windows-build":
            uploads = [step for step in workflow_steps(job)
                       if "upload-artifact@" in step and step not in diagnostics]
            if (len(uploads) != 1
                    or re.findall(r"^          name: ([^\n]+)$", uploads[0], re.MULTILINE)
                    != ["sirius-windows-full-native-attestation"]
                    or re.findall(r"^          path: ([^\n]+)$", uploads[0], re.MULTILINE)
                    != ["attestations/native-build/windows"]):
                errors.append(f"CI full native upload must have a distinct bounded artifact: {name}")
    return errors


def verify_integration_boundary_policy() -> None:
    targets = " ".join(INTEGRATION_TARGETS)
    controls = "|".join(name.replace(".", r"\.") for name in INTEGRATION_CONTROLS)
    integration_body = (
        f"    if: {INTEGRATION_CONDITION}\n"
        + "    steps:\n"
        + "      - run: cmake -DSIRIUS_ALIGNMENT_MODE=qualification\n"
        + "      - run: cmake --build --target "
        + targets
        + "\n"
        + "      - run: ctest --test-dir bin/integration --no-tests=error -R '^("
        + controls
        + ")$'\n"
        + "      - run: test ! -e mandatory_gate.json\n"
        + "      - run: test ! -e mandatory_gate.json\n"
    )
    native_evidence_body = (
        "      - if: github.event_name == 'workflow_dispatch'\n"
        "        run: cmake --build --target RunNativeBuildEvidence\n"
        "      - if: github.event_name == 'workflow_dispatch'\n"
        "        run: python scripts/verify-attestation.py --record-build "
        "--native-build-gate native_build_gate.json "
        "--native-build-gate-log native_build_gate_ctest.log "
        "--artifact native_build_gate_junit.xml --domain {domain}\n"
        "      - if: github.event_name == 'workflow_dispatch'\n"
        "        uses: actions/upload-artifact@0123456789012345678901234567890123456789\n"
        "        with:\n"
        "          name: sirius-{platform}-native-attestation\n"
        "          path: attestations/native-build/{platform}\n"
    )
    diagnostics = (
        "      - name: Preserve gate diagnostics\n"
        "        if: always()\n"
        "        uses: actions/upload-artifact@0123456789012345678901234567890123456789\n"
        "        with:\n"
        "          name: sirius-gate-diagnostics-${{ github.job }}\n"
        "          path: |\n"
        + "".join(f"            {path}\n" for path in GATE_DIAGNOSTIC_PATHS)
        + "          if-no-files-found: ignore\n"
    )
    windows_diagnostics = diagnostics.replace(
        "          if-no-files-found: ignore\n",
        "".join(f"            {path}\n" for path in WINDOWS_VULKAN_PREFLIGHT_DIAGNOSTIC_PATHS)
        + "          if-no-files-found: ignore\n",
    )
    valid = (
        "on:\n"
        "  workflow_dispatch:\n"
        "    inputs:\n"
        "      full_qualification:\n"
        "        type: boolean\n"
        "        default: false\n"
        "      windows_qualification_only:\n"
        "        type: boolean\n"
        "        default: false\n"
        "jobs:\n"
        + "".join(
            f"  {name}:\n"
            + (
                "    install_runtime: true\n"
                "    cache: false\n"
                "    runtime\\x64\n"
                "    vulkan-1.dll\n"
                "    $env:GITHUB_PATH\n"
                if name == "integration-windows-no-render"
                else ""
            )
            + integration_body
            + (WINDOWS_DIAGNOSTIC_BUILD_STAGE + WINDOWS_DIAGNOSTIC_BUILD_UPLOAD
               if name == "integration-windows-no-render" else "")
            + (
                native_evidence_body.format(domain="windows-native-build", platform="windows")
                + diagnostics
                if name != "integration-no-render"
                else ""
            )
            for name in NON_RENDER_INTEGRATION_JOBS
        )
        + "".join(
            f"  {name}:\n    if: "
            f"{NATIVE_QUALIFICATION_CONDITIONS.get(name, FULL_QUALIFICATION_CONDITION)}\n"
            "    steps:\n"
            + (
                "      - uses: actions/upload-artifact@0123456789012345678901234567890123456789\n"
                "        with:\n"
                f"          name: sirius-{name.removesuffix('-build')}-full-native-attestation\n"
                f"          path: attestations/native-build/{name.removesuffix('-build')}\n"
                if name == "windows-build" else ""
            )
            + (windows_diagnostics if name == "windows-build" else diagnostics)
            for name in FULL_QUALIFICATION_JOBS
        )
    )
    if integration_boundary_errors(valid):
        raise RuntimeError("integration-boundary policy rejected the strict split")
    weakened = valid.replace(
        "github.event_name == 'pull_request'", "github.event_name == 'push'", 1
    ).replace("ctest --test-dir", "ctest --preset", 1)
    if not integration_boundary_errors(weakened):
        raise RuntimeError("integration-boundary policy accepted full-estate PR execution")
    missing_windows_loader = valid.replace("    install_runtime: true\n", "", 1)
    if not integration_boundary_errors(missing_windows_loader):
        raise RuntimeError("integration-boundary policy accepted an unloadable Windows binary")
    cached_without_loader = valid.replace("    cache: false\n", "    cache: true\n", 1)
    if not integration_boundary_errors(cached_without_loader):
        raise RuntimeError("integration-boundary policy accepted the runtime-blind SDK cache")
    promotable_pull_request = valid.replace(
        "      - if: github.event_name == 'workflow_dispatch'\n"
        "        run: cmake --build --target RunNativeBuildEvidence\n",
        "      - run: cmake --build --target RunNativeBuildEvidence\n",
        1,
    )
    if not integration_boundary_errors(promotable_pull_request):
        raise RuntimeError("integration-boundary policy accepted PR-produced build evidence")
    driver_enabled = valid.replace(
        "    install_runtime: true\n",
        "    install_runtime: true\n    install_swiftshader: true\n",
        1,
    )
    if not integration_boundary_errors(driver_enabled):
        raise RuntimeError("integration-boundary policy accepted Windows driver execution")

    mutations = {
        "Windows missing diagnostic staging": valid.replace(WINDOWS_DIAGNOSTIC_BUILD_STAGE, "", 1),
        "Windows diagnostic upload before staging": valid.replace(
            WINDOWS_DIAGNOSTIC_BUILD_STAGE + WINDOWS_DIAGNOSTIC_BUILD_UPLOAD,
            WINDOWS_DIAGNOSTIC_BUILD_UPLOAD + WINDOWS_DIAGNOSTIC_BUILD_STAGE, 1),
        "Windows diagnostic PR upload": valid.replace(WINDOWS_DIAGNOSTIC_BUILD_UPLOAD,
            WINDOWS_DIAGNOSTIC_BUILD_UPLOAD.replace("        if: github.event_name == 'workflow_dispatch'\n", ""), 1),
        "Windows diagnostic always upload": valid.replace(WINDOWS_DIAGNOSTIC_BUILD_UPLOAD,
            WINDOWS_DIAGNOSTIC_BUILD_UPLOAD.replace("if: github.event_name == 'workflow_dispatch'", "if: always()"), 1),
        "Windows diagnostic unbounded volume": valid.replace(WINDOWS_DIAGNOSTIC_BUILD_UPLOAD,
            WINDOWS_DIAGNOSTIC_BUILD_UPLOAD.replace("bin/windows-msvc/tests/backend/Release/resources", "bin/windows-msvc/**"), 1),
        "Windows diagnostic missing identity": valid.replace(WINDOWS_DIAGNOSTIC_BUILD_UPLOAD,
            WINDOWS_DIAGNOSTIC_BUILD_UPLOAD.replace("            bin/windows-msvc/generated/sirius/windows-diagnostic-build-products.json\n", ""), 1),
        "Windows diagnostic hidden files omitted": valid.replace(WINDOWS_DIAGNOSTIC_BUILD_UPLOAD,
            WINDOWS_DIAGNOSTIC_BUILD_UPLOAD.replace("include-hidden-files: true", "include-hidden-files: false"), 1),
        "Windows diagnostic product promotion": valid.replace(WINDOWS_DIAGNOSTIC_BUILD_UPLOAD,
            WINDOWS_DIAGNOSTIC_BUILD_UPLOAD.replace("sirius-windows-diagnostic-build-products", "sirius-windows-native-attestation"), 1),
        "diagnostic attestation name": valid.replace(
            "name: sirius-gate-diagnostics-${{ github.job }}",
            "name: sirius-windows-native-attestation", 1),
        "diagnostic attestation scope": valid.replace(
            "            bin/**/generated/sirius/*gate*.json\n",
            "            attestations/**\n", 1),
        "diagnostic unbounded scope": valid.replace(
            "            bin/**/generated/sirius/*gate*.json\n", "            **/*\n", 1),
        "diagnostic missing failure guard": valid.replace(
            "        if: always()\n", "        if: success()\n", 1),
        "diagnostic extra execution": valid.replace(
            "      - name: Preserve gate diagnostics\n",
            "      - name: Preserve gate diagnostics\n        run: ctest --preset linux-ci\n", 1),
        "attestation always guard": valid.replace(
            "      - if: github.event_name == 'workflow_dispatch'\n"
            "        uses: actions/upload-artifact@",
            "      - if: always()\n        uses: actions/upload-artifact@", 1),
        "default-on runtime": valid.replace("        default: false", "        default: true", 1),
        "string runtime input": valid.replace("        type: boolean", "        type: string", 1),
        "missing runtime default": valid.replace("        default: false\n", "", 1),
        "duplicated runtime default": valid.replace(
            "        default: false\n", "        default: false\n        default: true\n", 1),
    }
    for condition in (
        "true",
        "github.event_name == 'push' || true",
        "github.event_name == 'push' || inputs.full_qualification == true",
        "github.event_name == 'push' || github.event_name == 'pull_request'",
        "github.event_name == 'push' || github.event_name == 'workflow_dispatch'",
        "github.event_name == 'push' || (github.event_name == 'workflow_dispatch' && inputs.windows_qualification_only != true)",
        "github.event_name == 'push' || (github.event_name == 'workflow_dispatch' && inputs.full_qualification == true)",
    ):
        mutations[condition] = valid.replace(FULL_QUALIFICATION_CONDITION, condition, 1)
    for name, condition in NATIVE_QUALIFICATION_CONDITIONS.items():
        mutations[f"{name} only dispatch runs Linux qualification"] = valid.replace(
            FULL_QUALIFICATION_CONDITION, condition, 1)
        mutations[f"{name} only dispatch skips its native qualification"] = valid.replace(
            f"  {name}:\n    if: {condition}",
            f"  {name}:\n    if: {FULL_QUALIFICATION_CONDITION}", 1)
    mutations["retired macOS job"] = valid + "  macos-build:\n    runs-on: macos-15\n"
    mutations["Windows qualification input defaults on"] = valid.replace(
        "      windows_qualification_only:\n        type: boolean\n        default: false\n",
        "      windows_qualification_only:\n        type: boolean\n        default: true\n",
        1,
    )
    for condition in (
        "true",
        "github.event_name == 'pull_request' || github.event_name == 'workflow_dispatch'",
        "github.event_name == 'pull_request' && inputs.windows_qualification_only != true",
    ):
        mutations["integration boundary " + condition] = valid.replace(
            INTEGRATION_CONDITION, condition, 1)
    boolean_input = (
        "      full_qualification:\n"
        "        type: boolean\n"
        "        default: false\n"
    )
    for description, replacement in {
        "default on": boolean_input.replace("default: false", "default: true"),
        "string type": boolean_input.replace("type: boolean", "type: string"),
        "missing default": boolean_input.replace("        default: false\n", ""),
        "duplicate default": boolean_input + "        default: false\n",
        "missing input": "",
        "duplicate input": boolean_input * 2,
    }.items():
        mutations["dispatch input " + description] = valid.replace(boolean_input, replacement, 1)
    mutations["windows full/integration artifact collision"] = valid.replace(
        "name: sirius-windows-full-native-attestation",
        "name: sirius-windows-native-attestation", 1)
    for path in WINDOWS_VULKAN_PREFLIGHT_DIAGNOSTIC_PATHS:
        mutations["Windows missing preflight " + path] = valid.replace(
            "            " + path + "\n", "", 1)
    mutations["Windows unbounded preflight diagnostics"] = valid.replace(
        "            " + WINDOWS_VULKAN_PREFLIGHT_DIAGNOSTIC_PATHS[0] + "\n",
        "            bin/windows-msvc/generated/sirius/**\n", 1)
    mutations["preflight diagnostics in integration job"] = valid.replace(
        diagnostics, windows_diagnostics, 1)
    for description, mutated in mutations.items():
        if mutated == valid or not integration_boundary_errors(mutated):
            raise RuntimeError(f"integration-boundary policy accepted {description}")


def verify_immutable_input_policy() -> None:
    revision = "a" * 40
    digest = "b" * 64
    archive = f"https://codeload.github.com/example/source/tar.gz/{revision}"
    dependencies = (f"FetchContent_Declare(example\n    URL {archive}\n"
                    f"    URL_HASH SHA256={digest}\n)\n")
    if immutable_input_errors(f"- uses: actions/example@{revision}\n", dependencies):
        raise RuntimeError("immutable build-input policy rejected a pinned source archive")
    weakened = immutable_input_errors(
        "- uses: actions/example@v1\n"
        "curl --fail --location https://example.invalid/download/latest/tool\n"
        "Invoke-WebRequest https://example.invalid/tool\n"
        "install_swiftshader: true\n",
        dependencies.replace(revision, "v1.2.3"),
    )
    if len(weakened) != 6:
        raise RuntimeError("immutable build-input policy accepted a mutable input")
    dirty_checkout = immutable_input_errors(
        "curl --fail --location https://example.invalid/slang --output slang.tgz\n"
        "sha256sum --check -\n",
        dependencies,
    )
    if dirty_checkout != ["CI downloads Slang into the qualification source tree"]:
        raise RuntimeError("immutable build-input policy accepted a dirty qualification tree")
    for weakened_dependencies in (
        dependencies.replace(f"    URL_HASH SHA256={digest}\n", ""),
        dependencies.replace(f"    URL_HASH SHA256={digest}\n",
                             f"    URL_HASH SHA256={digest}\n    URL_HASH SHA256={'c' * 64}\n"),
        dependencies.replace(")\n", "    GIT_REPOSITORY https://github.com/example/source\n)\n"),
    ):
        if not immutable_input_errors("", weakened_dependencies):
            raise RuntimeError("immutable build-input policy accepted a weakened source archive")


def strict_test_volume_errors(documents: dict[str, tuple[str, str]]) -> list[str]:
    errors: list[str] = []
    for name, (target, document) in documents.items():
        colocated = re.search(
            rf"set_target_properties\s*\(\s*{re.escape(target)}\s+PROPERTIES\s+"
            r'RUNTIME_OUTPUT_DIRECTORY\s+"\$<TARGET_FILE_DIR:sirius>"\s*\)',
            document,
            re.DOTALL,
        )
        if colocated is None:
            errors.append(
                f"{name} must place {target} in the exact sirius executable volume"
            )
        if "SIRIUS_RESOURCE_DIR" in document:
            errors.append(
                f"{name} must not substitute an environment-selected resource volume"
            )
    return errors


def verify_strict_test_volume_policy() -> None:
    runtime_directory = (
        'set_target_properties({target} PROPERTIES\n'
        '    RUNTIME_OUTPUT_DIRECTORY "$<TARGET_FILE_DIR:sirius>")\n'
    )
    valid = {
        "app": (
            "sirius_app_tests",
            runtime_directory.format(target="sirius_app_tests"),
        ),
        "render": (
            "sirius_render_tests",
            runtime_directory.format(target="sirius_render_tests"),
        ),
    }
    if strict_test_volume_errors(valid):
        raise RuntimeError("strict test-volume policy rejected exact product colocation")

    weakened = dict(valid)
    weakened["app"] = ("sirius_app_tests", "add_executable(sirius_app_tests)\n")
    weakened["render"] = (
        "sirius_render_tests",
        valid["render"][1] + 'ENVIRONMENT "SIRIUS_RESOURCE_DIR=/tmp/forged"\n',
    )
    if len(strict_test_volume_errors(weakened)) != 2:
        raise RuntimeError("strict test-volume policy accepted a substituted volume")


def native_runtime_preflight_errors(source: str) -> list[str]:
    """Keep complete compilation, exact-candidate preflight and Mandatory in order."""
    errors: list[str] = []
    try:
        tree = ast.parse(source)
        function = next(node for node in tree.body if isinstance(node, ast.FunctionDef)
                        and node.name == "write_runtime_attestation")
        target_values = [ast.literal_eval(node.value) for node in tree.body
                         if isinstance(node, ast.Assign) and any(
                             isinstance(target, ast.Name) and target.id == "NATIVE_COMPILE_TARGETS"
                             for target in node.targets)]
    except (SyntaxError, StopIteration, ValueError, TypeError):
        return ["native runtime compile/preflight authority is missing or malformed"]
    if target_values != [INTEGRATION_TARGETS]:
        errors.append("native runtime preflight compile must retain the complete integration topology")

    def same(node: ast.AST, expression: str) -> bool:
        return ast.dump(node) == ast.dump(ast.parse(expression, mode="eval").body)

    run_calls = sorted((node for node in ast.walk(function)
                        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                        and node.func.id == "run"), key=lambda node: (node.lineno, node.col_offset))
    expected = (
        "run(configure_command, live=True)",
        'run(["cmake", "--build", "--preset", profile.preset, "--target", *NATIVE_COMPILE_TARGETS], live=True)',
        'run(["cmake", "--build", "--preset", profile.preset, "--target", "RunMandatoryTests"], '
        'environment=environment, live=True)',
    )
    direct_calls = [node.value for node in function.body if isinstance(node, ast.Expr)]
    if (len(run_calls) < 3 or any(not same(node, expression) or node not in direct_calls
                                 for node, expression in zip(run_calls, expected))):
        errors.append("native runtime must compile explicit targets before preflight and retain its full Mandatory build")

    assignments = [node for node in function.body if isinstance(node, ast.Assign)]

    def assigned(name: str) -> list[ast.Assign]:
        return [node for node in assignments if len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name) and node.targets[0].id == name]

    binary, preflight, environment = (assigned(name) for name in ("binary", "preflight", "environment"))
    selection = [node for node in assignments if len(node.targets) == 1
                 and isinstance(node.targets[0], ast.Subscript)
                 and same(node.targets[0].value, "environment")
                 and same(node.targets[0].slice, '"SIRIUS_VULKAN_DEVICE"')
                 and same(node.value, 'str(preflight["device"]["index"])')]
    if (len(binary) != 1 or not same(binary[0].value, "executable_for(profile)")
            or len(preflight) != 1 or not same(preflight[0].value,
                "run_preflight(argparse.Namespace(profile=profile.domain, candidate=binary, "
                "expected_revision=revision, device_pattern=args.device_pattern))")
            or len(environment) != 1 or not same(environment[0].value, "os.environ.copy()")
            or len(selection) != 1 or len(run_calls) < 3
            or not (run_calls[1].lineno < binary[0].lineno < preflight[0].lineno
                    < environment[0].lineno < selection[0].lineno < run_calls[2].lineno)):
        errors.append("native runtime must directly preflight its exact candidate/profile/revision and bind the selection before Mandatory")
    for name in ("inspect_candidate_authority", "run_preflight"):
        if not any(isinstance(node, ast.ImportFrom) and node.module == "attestation_preflight"
                   and any(alias.name == name and alias.asname is None for alias in node.names)
                   for node in tree.body):
            errors.append("native runtime does not use the existing preflight authority: " + name)

    def checks(expression: str) -> list[ast.Call]:
        return [node for node in direct_calls if isinstance(node, ast.Call)
                and isinstance(node.func, ast.Name) and node.func.id == "require"
                and node.args and same(node.args[0], expression)]

    authority = checks('{"path": str(binary.resolve()), **inspect_candidate_authority(binary, revision)} == preflight["candidate"]')
    copies = [node for node in direct_calls if same(node, "shutil.copy2(binary, qualification_executable_path)")]
    reports = [node for node in assigned("report") if same(node.value,
        'verifier.stage_qualification_ctest(mandatory_gate_path, ROOT / "bin" / profile.preset, '
        'ctest_inventory_path, report_path, revision)')]
    ctest_commands = [node for node in ast.walk(function) if isinstance(node, ast.List)
                      and node.elts and same(node.elts[0], '"ctest"')]
    final_selection = [node for node in assigned("selected") if same(node.value,
        "select_physical_device(inventory, profile, args.device_pattern)")]
    recordings = [node for node in direct_calls if isinstance(node, ast.Call)
                  and same(node.func, "inventory_path.write_text")]
    devices = checks('selected == preflight["device"]')
    if (len(authority) != 1 or len(copies) != 1 or len(run_calls) < 3
            or not run_calls[2].lineno < authority[0].lineno < copies[0].lineno):
        errors.append("native runtime must recheck the full existing candidate authority after Mandatory before copying it")
    if (len(reports) != 1 or len(run_calls) < 3 or not run_calls[2].lineno < reports[0].lineno
            or len(ctest_commands) != 1 or not same(ctest_commands[0],
                '["ctest", "--test-dir", str(ROOT / "bin" / profile.preset), "--show-only=json-v1"]')):
        errors.append("native runtime must stage the complete Mandatory estate once and only inventory CTest separately")
    if (len(final_selection) != 1 or len(recordings) != 1 or len(devices) != 2
            or not any(final_selection[0].lineno < node.lineno < recordings[0].lineno
                       for node in devices)):
        errors.append("native runtime must bind its final inventory to the preflight device before recording it")
    return errors


def verify_native_runtime_preflight_policy(source: str) -> None:
    """Source-only ordering controls; no compiler, candidate or provider execution."""
    if native_runtime_preflight_errors(source):
        raise RuntimeError("native runtime preflight policy rejected its valid producer")
    function = next(node for node in ast.parse(source).body if isinstance(node, ast.FunctionDef)
                    and node.name == "write_runtime_attestation")
    lines = source.splitlines(keepends=True)

    def block(node: ast.AST) -> str:
        return "".join(lines[node.lineno - 1:node.end_lineno])

    runs = [node for node in function.body if isinstance(node, ast.Expr)
            and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Name)
            and node.value.func.id == "run"]
    compile_block, mandatory_block = block(runs[1]), block(runs[2])
    preflight_block = block(next(node for node in function.body if isinstance(node, ast.Assign)
                                and any(isinstance(target, ast.Name) and target.id == "preflight"
                                        for target in node.targets)))
    authority_block = block(next(node for node in function.body if isinstance(node, ast.Expr)
                                 and isinstance(node.value, ast.Call)
                                 and any(isinstance(child, ast.Name) and child.id == "inspect_candidate_authority"
                                         for child in ast.walk(node))))
    final_device_block = block(next(node for node in reversed(function.body)
                                    if isinstance(node, ast.Expr) and isinstance(node.value, ast.Call)
                                    and node.value.args and ast.dump(node.value.args[0])
                                    == ast.dump(ast.parse('selected == preflight["device"]', mode="eval").body)))
    mutations = {
        "early default build": source.replace(compile_block,
            '    run(["cmake", "--build", "--preset", profile.preset])\n', 1),
        "early Mandatory build": source.replace(compile_block, mandatory_block + compile_block, 1),
        "missing Mandatory build": source.replace(mandatory_block, "", 1),
        "buffered Mandatory build": source.replace(mandatory_block,
            mandatory_block.replace(", live=True", ""), 1),
        "missing preflight": source.replace(preflight_block, "", 1),
        "late preflight": source.replace(preflight_block, "", 1).replace(
            mandatory_block, mandatory_block + preflight_block, 1),
        "conditional preflight": source.replace(preflight_block,
            "    if False:\n" + "".join("    " + line for line in preflight_block.splitlines(keepends=True)), 1),
        "missing test executable": source.replace('    "sirius_backend_tests",\n', "", 1),
        "Mandatory target in compile stage": source.replace('    "SiriusAlignmentGate",\n',
            '    "RunMandatoryTests",\n', 1),
        "wrong profile": source.replace("profile=profile.domain", 'profile="windows-native-build"', 1),
        "wrong candidate": source.replace("candidate=binary", 'candidate=Path("other")', 1),
        "unbound revision": source.replace("expected_revision=revision", "expected_revision=None", 1),
        "ignored requested device": source.replace("device_pattern=args.device_pattern", "device_pattern=None", 1),
        "unbound Mandatory device": source.replace(
            'str(preflight["device"]["index"])', '"0"', 1),
        "unbound Mandatory environment": source.replace(mandatory_block,
            '    run(["cmake", "--build", "--preset", profile.preset])\n', 1),
        "missing post-Mandatory authority": source.replace(authority_block, "", 1),
        "early post-Mandatory authority": source.replace(authority_block, "", 1).replace(
            mandatory_block, authority_block + mandatory_block, 1),
        "unbound post-Mandatory authority": source.replace(
            "inspect_candidate_authority(binary, revision)", "inspect_candidate_authority(binary, None)", 1),
        "missing final device continuity": source.replace(final_device_block, "", 1),
        "second CTest execution": source.replace(mandatory_block, mandatory_block
            + '    run(["ctest", "--output-junit", str(report_path)], environment=environment, live=True)\n', 1),
        "substituted native test gate": source.replace('verifier.stage_qualification_ctest(mandatory_gate_path,',
            'verifier.stage_qualification_ctest(other_gate_path,', 1),
    }
    for label, invalid in mutations.items():
        if invalid == source or not native_runtime_preflight_errors(invalid):
            raise RuntimeError("native runtime preflight policy accepted " + label)


def attestation_preflight_errors(
    preflight: str,
    reuse: str,
    native_producer: str,
    viewer_producer: str,
    tests: str,
    documentation: str,
) -> list[str]:
    errors: list[str] = []
    permitted = re.search(
        r"PERMITTED_CANDIDATE_QUERIES\s*=\s*\{(?P<body>.*?)\n\}",
        preflight,
        re.DOTALL,
    )
    if permitted is None:
        errors.append("attestation preflight has no closed candidate-query set")
    else:
        body = permitted.group("body")
        for query in ('("--json", "info", "system")',
                      '("--json", "info", "readiness")'):
            if query not in body:
                errors.append(f"attestation preflight omits permitted query {query}")
        if any(token in body for token in ('"render"', '"view"', '"test"')):
            errors.append("attestation preflight permits an execution command")

    runner = re.search(
        r"def run_candidate_json\(.*?(?=\ndef clean_source_revision\()",
        preflight,
        re.DOTALL,
    )
    if runner is None or runner.group(0).count("subprocess.run(") != 1:
        errors.append("attestation preflight candidate execution has no single authority")
    elif (
        "arguments in PERMITTED_CANDIDATE_QUERIES" not in runner.group(0)
        or "[str(candidate), *arguments]" not in runner.group(0)
    ):
        errors.append("attestation preflight candidate execution can bypass its query set")
    without_runner = preflight if runner is None else preflight.replace(runner.group(0), "")
    if without_runner.count("subprocess.run(") != 2:
        errors.append("attestation preflight contains a non-git subprocess route")

    for marker in (
        '"kind": "sirius-attestation-preflight"',
        '"status": "ready-for-external-execution"',
        '"promotable": False',
        '"external_execution_completed": False',
        '"domains" not in report',
        '"artifacts" not in report',
        "output_path_is_safe",
        'run_candidate_json(Path("unused"), ("render",), {})',
    ):
        if marker not in preflight:
            errors.append(f"attestation preflight omits fail-closed marker {marker}")
    if "from attestation_preflight import self_test as preflight_self_test" not in native_producer:
        errors.append("native producer self-test does not exercise attestation preflight")
    if "preflight_self_test()" not in native_producer:
        errors.append("native producer does not run the imported preflight controls")
    errors.extend(native_runtime_preflight_errors(native_producer))
    if "verify_native_runtime_preflight_policy(Path(__file__).read_text(" not in native_producer:
        errors.append("native producer self-test omits source-only preflight ordering controls")
    if "subprocess.run(" in reuse:
        errors.append("qualification reuse introduced an execution subprocess")
    for marker in (
        "verifier.verify_document(document, record_path)",
        '"windows-native-vulkan" in domains',
        '"viewer-native-window-input" not in domains',
        'document.get("device") == selected',
        "verify_current_volume(candidate, document, reusable, record_path)",
        '"promotable": False',
    ):
        if marker not in reuse:
            errors.append(f"qualification reuse omits authority marker {marker}")
    if (
        "from reuse_qualification_evidence import self_test "
        "as qualification_reuse_self_test" not in native_producer
        or "qualification_reuse_self_test()" not in native_producer
    ):
        errors.append("native producer self-test does not exercise qualification reuse")
    for marker in (
        "reuse.prepare_reuse(",
        "reuse.verify_current_volume(",
        '"SIRIUS_VIEWER_INPUT_TRANSCRIPT"',
        "IDLE_PRIORITY_CLASS",
        "verifier.verify_document_against_source(",
    ):
        if marker not in viewer_producer:
            errors.append(f"viewer producer omits qualification-reuse marker {marker}")
    control = "OperationalAttestation.PreflightAndNativeRuntimeRejectFalseHostDevice"
    if tests.count(control) != 2:
        errors.append("attestation preflight control is not one exact configured CTest")
    if "scripts/attestation_preflight.py" not in documentation:
        errors.append("attestation preflight has no operator documentation")
    if "scripts/validate-physical.py" not in documentation:
        errors.append("qualification reuse has no operator documentation")
    return errors
