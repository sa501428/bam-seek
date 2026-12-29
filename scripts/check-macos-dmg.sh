#!/usr/bin/env bash
# Checks that a BAM Seek DMG is self-contained: every library and executable
# in the app links only to the bundle or to macOS, and the signature verifies.
#   ./scripts/check-macos-dmg.sh build-package-macos/packages/BAM-Seek-*.dmg
set -euo pipefail

dmg="${1:?usage: $0 path/to/BAM-Seek.dmg}"
mount_point="$(mktemp -d)"
hdiutil attach -nobrowse -readonly -mountpoint "${mount_point}" "${dmg}" >/dev/null
trap 'hdiutil detach "${mount_point}" >/dev/null || true' EXIT
app="${mount_point}/BAM Seek.app"
[[ -d "${app}" ]] || { echo "BAM Seek.app is missing from ${dmg}" >&2; exit 1; }

status=0
while IFS= read -r -d '' file; do
    file -b "${file}" | grep -q 'Mach-O' || continue
    own_id="$(otool -D "${file}" | tail -n +2)"
    while IFS= read -r dependency; do
        [[ -n "${own_id}" && "${dependency}" == "${own_id}" ]] && continue
        case "${dependency}" in
            @rpath/*|@executable_path/*|@loader_path/*|/usr/lib/*|/System/*) ;;
            *) echo "${file#"${app}/"} links outside the bundle: ${dependency}"; status=1 ;;
        esac
    done < <(otool -L "${file}" | tail -n +2 | sed -E 's/^[[:space:]]+//; s/ \(compatibility.*$//')
done < <(find "${app}/Contents" -type f -print0)

codesign --verify --deep --strict "${app}"
if (( status == 0 )); then echo "${dmg}: self-contained and signature verified"; fi
exit "${status}"
