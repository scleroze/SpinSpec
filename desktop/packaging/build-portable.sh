#!/usr/bin/env bash
# Build and stage a Windows x64 portable package using MSYS2 UCRT64.
# Run from repository root; no installation on the target PC is required.
set -euo pipefail
if [[ ${MSYSTEM:-} != UCRT64 ]]; then
    echo "Run this script in an MSYS2 UCRT64 shell." >&2
    exit 1
fi
cd "$(git rev-parse --show-toplevel)"
revision=$(git rev-parse HEAD)
build=build
package=dist/SpinSpecDesktop-1.0.0-win64
mkdir -p "$build" dist
if [[ -e "$package" ]]; then
    echo "Remove or rename the previous package directory first: $package" >&2
    exit 1
fi

gcc -std=c11 -O3 -Wall -Wextra -Wpedantic \
    desktop/main.c desktop/basis.c desktop/hamiltonian.c \
    desktop/diagonalize.c desktop/observer.c desktop/energy_levels.c \
    desktop/spectrum.c desktop/set_reader.c desktop/run_store.c \
    desktop/binary_spectrum.c -o "$build/spinspec.exe" -lopenblas -lpsapi -lm
gcc -std=c11 -O3 -Wall -Wextra -Wpedantic \
    desktop/ssp_read.c desktop/frequency_grid.c desktop/lorentz_fft.c \
    -o "$build/ssp_read_window.exe" -lgsl -lgslcblas -lm
cmake -S desktop/gui -B "$build/desktop-gui" -G Ninja \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$(cygpath -m /ucrt64)"
cmake --build "$build/desktop-gui"
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror \
    desktop/tests/test_preview_policy.cpp -o "$build/test_preview_policy.exe"
"$build/test_preview_policy.exe"

mkdir -p "$package"
cp "$build/spinspec.exe" "$build/ssp_read_window.exe" \
    "$build/desktop-gui/SpinSpecDesktop.exe" \
    "$build/desktop-gui/SpinSpecIsotopeMix.exe" "$package/"
# Deploy Qt plugins, not just DLL imports (qwindows, image formats, etc.).
deploy=""
for name in windeployqt6 windeployqt; do
    if command -v "$name" >/dev/null; then deploy=$(command -v "$name"); break; fi
done
if [[ -z "$deploy" ]]; then
    echo "Qt deployment tool not found." >&2
    exit 1
fi
"$deploy" --release --no-translations --no-compiler-runtime \
    "$(cygpath -m "$package/SpinSpecDesktop.exe")"
test -f "$package/platforms/qwindows.dll"
printf '[Paths]\nPrefix=.\nPlugins=.\n' > "$package/qt.conf"

# Resolve the *transitive* PE imports for all executables, DLLs and
# plugins. Copy UCRT64 runtime DLLs; never copy Windows system DLLs.
system32="$(cygpath -u "${SYSTEMROOT:-C:\\Windows}")/System32"
while :; do
    changed=0
    while IFS= read -r -d '' binary; do
        imports=$(objdump -p "$binary")
        while IFS= read -r dll; do
            [[ -n "$dll" ]] || continue
            [[ -f "$package/$dll" ]] && continue
            case "${dll,,}" in api-ms-win-*|ext-ms-win-*) continue;; esac
            if [[ -f "/ucrt64/bin/$dll" ]]; then
                cp "/ucrt64/bin/$dll" "$package/"
                changed=1
            elif [[ -f "$system32/$dll" ]]; then
                continue
            else
                echo "Unresolved import $dll in $binary" >&2
                exit 1
            fi
        done < <(printf '%s\n' "$imports" | sed -n 's/^[[:space:]]*DLL Name:[[:space:]]*//p' | tr -d '\r')
    done < <(find "$package" -type f \( -iname '*.exe' -o -iname '*.dll' \) -print0)
    [[ "$changed" == 1 ]] || break
done

cp LICENSE "$package/LICENSE.txt"
cp CITATION.cff "$package/CITATION.cff"
cp desktop/packaging/README-portable.txt "$package/README.txt"
{
    printf 'SpinSpec Desktop 1.0.0 (Windows x64 UCRT64)\n'
    printf 'Source: https://github.com/scleroze/SpinSpec/tree/%s\n' "$revision"
    printf 'Source revision: %s\n\nMSYS2 installed package versions:\n' "$revision"
    pacman -Q
} > "$package/BUILD-INFO.txt"
# Retain the installed dependency notices and exact build provenance.
if [[ -d /ucrt64/share/licenses ]]; then
    mkdir -p "$package/third-party-licenses"
    cp -R /ucrt64/share/licenses/. "$package/third-party-licenses/"
fi
echo "Staged $package"
