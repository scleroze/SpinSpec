#!/usr/bin/env bash
# Archive the corresponding source of every third-party runtime DLL
# shipped in the portable package. Fail closed on unknown ownership,
# missing source archives, invalid signatures or oversized release assets.
set -euo pipefail
[[ ${MSYSTEM:-} == UCRT64 ]] || { echo "UCRT64 required" >&2; exit 1; }
cd "$(git rev-parse --show-toplevel)"
package=dist/SpinSpecDesktop-1.0.0-win64
[[ -f "$package/SpinSpecDesktop.exe" ]] || exit 1
stage=dist/corresponding-source
out=dist/release
mkdir -p "$stage/msys2" "$out"
qtplugins="$(cygpath -u "$(qtpaths6 --query QT_INSTALL_PLUGINS | tr -d '\r')")"
test -d "$qtplugins"
# The vendor keyring is distributed as ASCII-armored OpenPGP keys.
# gpgv expects a binary public keyring; use an isolated temporary home.
keyhome=$(mktemp -d)
trap 'rm -rf "$keyhome"' EXIT
vendor_keys=/usr/share/pacman/keyrings/msys2.gpg
test -s "$vendor_keys"
if head -c 5 "$vendor_keys" | grep -q -- '-----'; then
    gpg --batch --homedir "$keyhome" --dearmor --output "$keyhome/msys2-public.gpg" "$vendor_keys"
else
    cp "$vendor_keys" "$keyhome/msys2-public.gpg"
fi
manifest="$package/RUNTIME-SOURCES.tsv"
printf 'dll\tbinary_package\tversion\tpackage_base\tsource_archive\tsource_url\n' > "$manifest"
declare -A archived=() notified=()
while IFS= read -r -d '' dll; do
    rel=${dll#"$package/"}
    name=${dll##*/}
    if [[ -f "/ucrt64/bin/$name" ]]; then
        installed="/ucrt64/bin/$name"
    elif [[ -f "$qtplugins/$rel" ]]; then
        installed="$qtplugins/$rel"
    else
        echo "Unknown runtime origin: $rel" >&2
        exit 1
    fi
    owner=$(pacman -Qqo "$installed")
    [[ "$owner" == mingw-w64-ucrt-x86_64-* ]] || { echo "Unexpected owner $owner" >&2; exit 1; }
    version=$(pacman -Q "$owner" | cut -d' ' -f2)
    # The local pacman database records the package base, including
    # split packages (e.g. libgcc -> gcc, libwinpthread -> winpthreads).
    desc="/var/lib/pacman/local/$owner-$version/desc"
    if [[ ! -f "$desc" ]]; then
        # MSYS2 may encode a version epoch differently in the filename.
        desc=$(find /var/lib/pacman/local -mindepth 2 -maxdepth 2 \
            -path "*/$owner-*/desc" -print -quit)
    fi
    base=""
    if [[ -f "$desc" ]]; then
        base=$(awk '/^%BASE%$/ {getline; print; exit}' "$desc")
    fi
    plain_version=${version#*:}
    if [[ -z "$base" ]]; then
        # Resolve the exact source link from the official package page.
        # Refuse it if the page describes a different package version.
        page=$(curl --fail --silent --show-error --location "https://packages.msys2.org/packages/$owner")
        source_link=$(printf '%s' "$page" | grep -oE 'https://[^"<> ]+/mingw/sources/[^"<> ]+\.src\.tar\.zst' | sort -u | head -1)
        filename=${source_link##*/}
        suffix="-$plain_version.src.tar.zst"
        [[ "$filename" == *"$suffix" ]] || { echo "Version mismatch for $owner $version" >&2; exit 1; }
        base=${filename%"$suffix"}
    fi
    [[ "$base" == mingw-w64-* && "$base" =~ ^[A-Za-z0-9._+-]+$ && "$plain_version" =~ ^[A-Za-z0-9._+~-]+$ ]] || exit 1
    filename="$base-$plain_version.src.tar.zst"
    url="https://repo.msys2.org/mingw/sources/$filename"
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$rel" "$owner" "$version" "$base" "$filename" "$url" >> "$manifest"
    if [[ ! -v notified["$owner"] ]]; then
        pacman -Qi "$owner" >> "$package/RUNTIME-LICENSES.txt"
        printf '\n' >> "$package/RUNTIME-LICENSES.txt"
        notified["$owner"]=1
    fi
    if [[ ! -v archived["$filename"] ]]; then
        echo "Archiving $filename"
        archive="$stage/msys2/$filename"
        curl --fail --show-error --silent --location --retry 3 "$url" -o "$archive"
        curl --fail --show-error --silent --location --retry 3 "$url.sig" -o "$archive.sig"
        # Verify using the vendor's installed public keyring directly;
        # pacman-key requires writable private trustdb permissions even
        # for detached verification on the hosted Windows runner.
        gpgv --homedir "$keyhome" --keyring "$keyhome/msys2-public.gpg" "$archive.sig" "$archive"
        listing=$(tar -tf "$archive")
        if ! printf '%s\n' "$listing" | grep -E '(^|/)PKGBUILD$' >/dev/null; then
            echo "No build recipe in $filename" >&2
            exit 1
        fi
        archived["$filename"]=1
    fi
done < <(find "$package" -type f -iname '*.dll' -print0)
(( ${#archived[@]} > 0 ))
# Include the exact SpinSpec source revision, build and deployment scripts.
git archive --format=tar.gz --prefix=SpinSpec/ -o "$stage/SpinSpec-source.tar.gz" HEAD
cp "$package/RUNTIME-SOURCES.tsv" "$package/RUNTIME-LICENSES.txt" "$package/BUILD-INFO.txt" "$stage/"
cp LICENSE "$stage/SpinSpec-LICENSE.txt"
cat > "$stage/README.txt" <<'EOF'
Complete source snapshot for SpinSpec Desktop 1.0.0 and the MSYS2 runtime
packages used in this build. Each source archive is the exact version
listed in RUNTIME-SOURCES.tsv, with its original MSYS2 signature.
The archives contain upstream sources and MSYS2 build recipes/patches.
SpinSpec-source.tar.gz contains this build's source and packaging scripts.
See each source archive and the binary package's third-party-licenses
directory for copyright and license notices. All components retain
their respective licenses. SpinSpec itself is GPL-3.0-or-later.
EOF
(
    cd "$stage"
    find . -type f ! -name SHA256SUMS.txt -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS.txt
)
tar -cf "$out/SpinSpecDesktop-1.0.0-corresponding-sources.tar" -C "$stage" .
size=$(stat -c %s "$out/SpinSpecDesktop-1.0.0-corresponding-sources.tar")
(( size < 2000000000 )) || { echo "Source asset too large for a single GitHub release asset" >&2; exit 1; }
echo "Source bundle complete: $size bytes; ${#archived[@]} unique runtime source archives."
