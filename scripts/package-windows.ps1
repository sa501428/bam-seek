<#
.SYNOPSIS
Builds BAM Seek and its Windows installers (.exe and/or .msi).

.DESCRIPTION
Windows builds use MSYS2's UCRT64 toolchain, which provides Qt 6, an HTSlib
with HTTPS support, GCC, CMake, Ninja, and NSIS as prebuilt packages.

With -InstallPrerequisites the script installs everything it needs: MSYS2
(via winget) and its packages, and, for the .msi, the .NET SDK (via winget)
and the WiX 4 tool. Without it the script only checks for them.

.EXAMPLE
./scripts/package-windows.ps1 -InstallPrerequisites    # first run: install tools, build .exe and .msi
./scripts/package-windows.ps1                          # .exe and .msi
./scripts/package-windows.ps1 -InstallerFormat NSIS    # .exe only
./scripts/package-windows.ps1 -InstallerFormat WIX     # .msi only
#>
[CmdletBinding()]
param(
    [ValidateSet("Both", "NSIS", "WIX")]
    [string]$InstallerFormat = "Both",
    [string]$Msys2Root = $(if ($env:MSYS2_ROOT) { $env:MSYS2_ROOT } else { "C:\msys64" }),
    [string]$BuildDirectory = "",
    [switch]$InstallPrerequisites
)

$ErrorActionPreference = "Stop"
$sourceDirectory = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot ".."))
$wixVersion = "4.0.4"

function Test-Command([string]$Name) {
    return [bool](Get-Command $Name -ErrorAction SilentlyContinue)
}

function Install-WithWinget([string]$Id) {
    if (-not (Test-Command "winget")) {
        throw "winget is not available. Install '$Id' manually (see the README), then rerun this script."
    }
    & winget install --id $Id --exact --accept-source-agreements --accept-package-agreements
    if ($LASTEXITCODE -ne 0) { throw "winget could not install $Id." }
}

# MSYS2 and its packages.
$bash = Join-Path $Msys2Root "usr\bin\bash.exe"
if (-not (Test-Path $bash)) {
    if (-not $InstallPrerequisites) {
        throw "MSYS2 was not found at $Msys2Root. Rerun with -InstallPrerequisites, or install MSYS2 from https://www.msys2.org and pass -Msys2Root."
    }
    Install-WithWinget "MSYS2.MSYS2"
    if (-not (Test-Path $bash)) { throw "MSYS2 was installed, but $bash was not found. Pass -Msys2Root." }
}

# The .msi needs the WiX 4 .NET tool.
if ($InstallerFormat -ne "NSIS") {
    $dotnetTools = Join-Path $env:USERPROFILE ".dotnet\tools"
    if ($env:PATH -notlike "*$dotnetTools*") { $env:PATH = "$dotnetTools;$env:PATH" }
    if (-not (Test-Command "wix")) {
        if (-not $InstallPrerequisites) {
            throw "WiX was not found. Rerun with -InstallPrerequisites, use -InstallerFormat NSIS for the .exe only, or install it: dotnet tool install --global wix --version $wixVersion"
        }
        if (-not (Test-Command "dotnet")) {
            Install-WithWinget "Microsoft.DotNet.SDK.8"
            $env:PATH = "$env:ProgramFiles\dotnet;$env:PATH"
        }
        & dotnet tool install --global wix --version $wixVersion
        if ($LASTEXITCODE -ne 0) { throw "Could not install the WiX tool." }
    }
    & wix extension add --global "WixToolset.UI.wixext/$wixVersion"
    if ($LASTEXITCODE -ne 0) { throw "Could not add the WiX UI extension." }
}

# Run the build in a UCRT64 login shell. MSYS2_PATH_TYPE=inherit keeps the
# Windows PATH (where wix lives) visible inside the shell.
$env:MSYSTEM = "UCRT64"
$env:CHERE_INVOKING = "1"
$env:MSYS2_PATH_TYPE = "inherit"
if ($InstallPrerequisites) { $env:BAM_SEEK_INSTALL_PACKAGES = "1" }
if (-not [string]::IsNullOrWhiteSpace($BuildDirectory)) {
    $env:BAM_SEEK_BUILD_DIRECTORY = (& (Join-Path $Msys2Root "usr\bin\cygpath.exe") -u ([System.IO.Path]::GetFullPath($BuildDirectory)))
}
Push-Location $sourceDirectory
try {
    if ($InstallPrerequisites) {
        # Bring MSYS2 itself up to date before installing packages.
        & $bash -lc "pacman -Syu --noconfirm"
        & $bash -lc "pacman -Syu --noconfirm"
    }
    & $bash -lc "./scripts/package-windows.sh $InstallerFormat"
    if ($LASTEXITCODE -ne 0) { throw "The Windows build failed." }
} finally {
    Pop-Location
}

$packages = if ([string]::IsNullOrWhiteSpace($BuildDirectory)) { Join-Path $sourceDirectory "build-package-windows\packages" } else { Join-Path $BuildDirectory "packages" }
Write-Host "Installer(s) and SHA-256 checksums written to $packages"
