# Verification & Reproduction Guide

Every manuscript in this repository is paired with a reproducible LaTeX source archive (`preprints/*/*-source.zip`) and a standalone deterministic verification suite (`verify/*/*.zip`, plus the 80 MB Choptuik archive on the `v1.0.0` GitHub Release).

---

## 1. Verify Checksums & Archive Integrity

```sh
# macOS
shasum -a 256 -c SHA256SUMS

# Linux
sha256sum -c SHA256SUMS
```

All tracked ZIPs can be CRC-checked with:

```sh
for z in preprints/*/*.zip verify/*/*.zip; do unzip -tq "$z"; done
```

---

## 2. Install FLINT/Arb and Python Dependencies

### Ubuntu 24.04 (Linux x86_64)
```sh
sudo apt-get update
sudo apt-get install -y build-essential g++ libflint-dev libgmp-dev libmpfr-dev python3-venv python3-dev unzip
python3 -m venv .venv
source .venv/bin/activate
pip install python-flint sympy numpy scipy
```

### macOS (Apple Silicon / Homebrew)
```sh
brew install flint gmp mpfr
python3 -m venv .venv
source .venv/bin/activate
pip install python-flint sympy numpy scipy
```

---

## 3. Run a Standalone Verifier

Extract any code archive into a clean temporary directory and run its verifier **with `-B` and assertions enabled** (never pass `-O` or `-OO` — the drivers intentionally refuse optimized execution):

```sh
# Example 1: Kerr Resonance Multiplicity (~30s)
unzip -q verify/kerr-geodesics/Kerr-Resonance-Code.zip -d /tmp/verify-kerr
(cd /tmp/verify-kerr && python3 -B run_all.py)

# Example 2: Christodoulou 3D Polar Instability (~3 min)
unzip -q verify/critical-collapse-and-censorship/Christodoulou-3D-Polar-Instability-code.zip -d /tmp/verify-christodoulou
(cd /tmp/verify-christodoulou && shasum -a 256 -c SHA256SUMS && python3 -B verify_all.py)
```

Each code ZIP contains its own `README` detailing exact flags, runtime, memory footprint, and architecture notes.

---

## 4. Verify `RefAplusB.dat` Against `arXiv:1203.3766` (Choptuik Paper)

The Choptuik all-$\ell$ mode-stability proof uses the exact background enclosure of Reiterer & Trubowitz (`arXiv:1203.3766`, *CMP* 368, 2019). Independent auditors should download the ancillary file `RefAplusB.dat` directly from `https://arxiv.org/src/1203.3766` and confirm its SHA-256 matches the copy pinned inside `Choptuik-All-Ell-Mode-Stability-code.zip`.

---

## 5. Rebuild Any PDF From Source

```sh
unzip -q preprints/critical-collapse-and-censorship/Christodoulou-3D-Polar-Instability-source.zip -d /tmp/build-paper
(cd /tmp/build-paper && for pass in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex; done)
```

Rebuilds are byte-identical on TeX Live 2022 (`pdfTeX 1.40.24`).
