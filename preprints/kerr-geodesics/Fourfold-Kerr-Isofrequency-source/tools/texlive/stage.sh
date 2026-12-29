# Source from the project root. Keep fonts and caches within the build tree.
unset TEXINPUTS TEXMFOUTPUT BIBINPUTS TEXMFDBS TEXMFCNF
export TMPDIR="$PWD/tmp" TEXMFHOME="$PWD/tmp/texmf" TEXMFVAR="$PWD/tmp/var" TEXMFCONFIG="$PWD/tmp/config"
export SOURCE_DATE_EPOCH=1798416000 FORCE_SOURCE_DATE=1 TZ=UTC OMP_NUM_THREADS=1
mkdir -p "$TEXMFHOME" "$TEXMFVAR" "$TEXMFCONFIG"
(
    cd tools/texlive
    if command -v sha256sum >/dev/null 2>&1; then
        sha256sum -c fonts.sha256
    else
        shasum -a 256 -c fonts.sha256
    fi
    for package in palatino mathpazo; do
        tar -xf "$package.tar.xz" -C "$TEXMFHOME"
    done
)
