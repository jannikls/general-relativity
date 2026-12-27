# General Relativity — Preprints & Computer-Assisted Proofs

This repository hosts self-contained preprints, reproducible LaTeX sources, deterministic computer-assisted verification suites, and audit notes in four-dimensional general relativity.

> **Status:** Repository scaffolded; manuscripts and verification packages are staged offline and have not yet been uploaded.

---

## Repository Structure

```text
general-relativity/
├── README.md                 # Overview, verification standards, disclosure, and licensing
├── CONTENTS.md               # Structured index of problem families, manuscripts, and runtimes
├── HISTORY.md                # Public changelog, errata, gap notices, and revisions
├── CITATION.cff              # Machine-readable citation metadata
├── LICENSE                   # Apache License 2.0 (code and verification tooling)
├── LICENSE-MANUSCRIPTS       # CC BY 4.0 (manuscripts, figures, and datasets)
├── preprints/                # Compiled PDFs and reproducible LaTeX source archives
├── verify/                   # Standalone deterministic FLINT/Arb & symbolic verifiers + SHA256SUMS
└── audits/                   # Independent audit notes, trusted computing bases, and caveats
```

---

## Verification Standards & Scope

Every manuscript added to `preprints/` is paired with a standalone verification archive in `verify/` and an explicit trusted-computing-base (TCB) summary in `audits/`:

- **Deterministic interval/ball arithmetic:** Quantitative bounds are checked via arbitrary-precision ball arithmetic (FLINT/Arb) and explicitly documented outward-rounded numerical kernels, with assertions enforced (`python3 -B`, refusing `-O`/`-OO`; C++ compiled without `NDEBUG` or `-ffast-math`).
- **Reproducible builds:** Every PDF is paired with a self-contained LaTeX source archive designed for byte-identical isolated compilation and verified against `SHA256SUMS`.
- **Public CI checks:** Fast and medium-runtime verification suites are executed automatically on clean Ubuntu runners via [`.github/workflows/verify.yml`](.github/workflows/verify.yml).

### Important Disclaimers

- **Pre-peer-review status:** Unless explicitly marked as published in `CONTENTS.md`, manuscripts in this repository are **preprints and research data** that have not yet undergone formal journal peer review. Independent human review and re-implementation of every proof and kernel remain essential.
- **Methodology & AI tooling disclosure:** Large language models and automated coding/research agents were used to assist in exploratory calculations, software engineering, literature checks, automated adversarial code/proof auditing, and manuscript drafting. All mathematical statements are backed by deterministic verification software where indicated, and the human author takes full responsibility for the released artifacts.
- **Credit, precedence, and concurrent work:** We defer completely to the general relativity and mathematical physics community on matters of credit, precedence, and concurrent work. If you spot overlapping prior art, missing citations, or any mathematical or computational error, please open an issue using the templates in [`.github/ISSUE_TEMPLATE/`](.github/ISSUE_TEMPLATE/) — confirmed errors and priority corrections are logged promptly in [`HISTORY.md`](HISTORY.md).

---

## Licensing

- **Code, build scripts, and verification software:** Licensed under the **Apache License 2.0** (see [`LICENSE`](LICENSE)).
- **Manuscripts, vector figures, and accompanying numerical datasets:** Licensed under **Creative Commons Attribution 4.0 International (CC BY 4.0)** (see [`LICENSE-MANUSCRIPTS`](LICENSE-MANUSCRIPTS)).
