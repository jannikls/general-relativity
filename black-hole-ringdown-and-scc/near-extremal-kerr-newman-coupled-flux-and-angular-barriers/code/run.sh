#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cd "$(dirname "$0")"
verify_files() {
    if command -v sha256sum >/dev/null; then
        sha256sum -c SHA256SUMS > /dev/null
    else
        shasum -a 256 -c SHA256SUMS > /dev/null
    fi
    echo "File digests verified"
}
case "${1:-}" in
    check)
        verify_files
        (cd flux && python3 src/verify.py)
        (cd tower && python3 src/verify.py)
        python3 compare.py
        python3 quantities.py
        ;;
    guards)
        python3 guards.py
        python3 challenges.py
        ;;
    transcripts)
        python3 formal.py
        ;;
    proofs)
        bash proofs.sh
        python3 formal.py live
        ;;
    numerical)
        for group in bounds flux series extended; do
            echo "Running $group"
            bash numerical.sh "$group"
        done
        python3 compare.py
        ;;
    paper)
        test "$#" -eq 3 || { echo "Usage: bash run.sh paper PDF SOURCE_DIRECTORY"; exit 2; }
        tmp=$(mktemp -d "$PWD/paper.XXXXXXXX")
        trap 'rm -rf -- "$tmp"' EXIT
        case "$2" in
            *.txt) cp "$2" "$tmp/layout";;
            *) pdftotext -layout "$2" "$tmp/layout";;
        esac
        python3 quantities.py "$tmp/layout" "$3/references.bib" receipts/numbers.tsv > "$tmp/numbers.tsv"
        (cd "$tmp" && python3 ../figures.py)
        for fig in phase barriers radius; do cmp "$tmp/$fig.tex" "$3/$fig.tex"; done
        echo "Inventory and three figure sources agree"
        ;;
    *)
        echo "Choose check, guards, transcripts, proofs, numerical or paper"
        exit 2
        ;;
esac
