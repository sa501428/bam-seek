#!/usr/bin/env bash
# Builds BAM Seek and its Windows installers. Run it in an MSYS2 UCRT64 shell
# (or let scripts/package-windows.ps1 run it for you):
#
#   ./scripts/package-windows.sh            # .exe (NSIS), plus .msi when WiX is installed
#   ./scripts/package-windows.sh NSIS       # .exe only
#   ./scripts/package-windows.sh WIX        # .msi only
#
# Set BAM_SEEK_BUILD_DIRECTORY to change the build directory and
# BAM_SEEK_INSTALL_PACKAGES=1 to install the MSYS2 packages first.
set -euo pipefail

if [[ "${MSYSTEM:-}" != "UCRT64" ]]; then
    echo "Run this script in an MSYS2 UCRT64 shell (MSYSTEM is '${MSYSTEM:-unset}')," >&2
    echo "or run scripts/package-windows.ps1 from PowerShell." >&2
    exit 1
fi

script_directory="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source_directory="$(cd "${script_directory}/.." && pwd)"
build_directory="${BAM_SEEK_BUILD_DIRECTORY:-${source_directory}/build-package-windows}"
format="${1:-Auto}"

packages=(
    mingw-w64-ucrt-x86_64-gcc
    mingw-w64-ucrt-x86_64-cmake
    mingw-w64-ucrt-x86_64-ninja
    mingw-w64-ucrt-x86_64-pkgconf
    mingw-w64-ucrt-x86_64-qt6-base
    mingw-w64-ucrt-x86_64-qt6-svg
    mingw-w64-ucrt-x86_64-htslib
    mingw-w64-ucrt-x86_64-zlib
    mingw-w64-ucrt-x86_64-ca-certificates
    mingw-w64-ucrt-x86_64-nsis
)
if [[ "${BAM_SEEK_INSTALL_PACKAGES:-0}" == "1" ]]; then
    pacman -S --needed --noconfirm "${packages[@]}"
fi

missing=()
for package in "${packages[@]}"; do
    pacman -Q "${package}" >/dev/null 2>&1 || missing+=("${package}")
done
if (( ${#missing[@]} > 0 )); then
    echo "Missing MSYS2 packages: ${missing[*]}" >&2
    echo "Install them with: pacman -S --needed ${packages[*]}" >&2
    exit 1
fi

have_wix=0
command -v wix >/dev/null 2>&1 && have_wix=1
case "${format}" in
    NSIS) generators=(NSIS) ;;
    WIX)
        if (( ! have_wix )); then
            echo "WiX was not found on PATH. Install it with:" >&2
            echo "  dotnet tool install --global wix --version 4.0.4" >&2
            echo "  wix extension add --global WixToolset.UI.wixext/4.0.4" >&2
            exit 1
        fi
        generators=(WIX)
        ;;
    Both|Auto)
        generators=(NSIS)
        if (( have_wix )); then
            generators+=(WIX)
        elif [[ "${format}" == "Both" ]]; then
            echo "WiX was not found on PATH; cannot build the .msi (see the README)." >&2
            exit 1
        else
            echo "WiX was not found on PATH; building only the .exe installer."
        fi
        ;;
    *) echo "Unknown installer format '${format}' (use NSIS, WIX, or Both)." >&2; exit 1 ;;
esac
generator_list="$(IFS=';'; echo "${generators[*]}")"

# HTSlib's htslib.pc records its include and library directories as absolute
# MSYS paths (includedir=/ucrt64/include), unlike most .pc files, which derive
# them from a prefix that pkgconf relocates. The native Windows CMake cannot
# open an MSYS path, so give pkgconf a copy written with Windows paths
# (D:/msys64/ucrt64/include). MSYS converts PKG_CONFIG_PATH for native tools.
msys_prefix="${MINGW_PREFIX:-/ucrt64}"
windows_prefix="$(cygpath -m "${msys_prefix}")"
pkgconfig_directory="$(cygpath -u "${build_directory}")/pkgconfig"
mkdir -p "${pkgconfig_directory}"
sed -E "s#(^|[=[:space:]]|-I|-L)${msys_prefix}(/|[[:space:]]|\$)#\\1${windows_prefix}\\2#g" \
    "${msys_prefix}/lib/pkgconfig/htslib.pc" > "${pkgconfig_directory}/htslib.pc"
export PKG_CONFIG_PATH="${pkgconfig_directory}${PKG_CONFIG_PATH:+:${PKG_CONFIG_PATH}}"

# -U makes CMake look HTSlib up again, in case an earlier configure cached it.
cmake \
    -S "${source_directory}" \
    -B "${build_directory}" \
    -U "__pkg_config_checked_HTSLIB" \
    -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DBUILD_TESTING=OFF \
    -DBAM_SEEK_ENABLE_PACKAGING=ON \
    "-DBAM_SEEK_WINDOWS_GENERATORS=${generator_list}"
cmake --build "${build_directory}" --parallel

for generator in "${generators[@]}"; do
    cpack --config "${build_directory}/CPackConfig.cmake" -C Release -G "${generator}"
done

echo "Installer(s) and SHA-256 checksums written to ${build_directory}/packages"
