# Contributing, Bug Reports & Priority Notices

Independent scrutiny, re-implementations, error reports, and literature corrections are warmly welcomed.

## Reporting a Mathematical or Computational Issue
Please open an issue using the **[Mathematical or Verification Gap](.github/ISSUE_TEMPLATE/mathematical-gap.md)** template with:
- The manuscript filename and commit/release tag (`v1.0.0`, etc.),
- The exact theorem, lemma, equation, or source file + line number,
- Any failing command or counterexample.

Confirmed errors will be acknowledged promptly in [`HISTORY.md`](HISTORY.md), accompanied by either a repaired certificate or an explicit gap/retraction notice.

## Reporting Prior or Concurrent Literature
We defer completely to the general relativity and mathematical physics community on credit, precedence, and concurrent work. Please open an issue using the **[Prior or Concurrent Work Notice](.github/ISSUE_TEMPLATE/priority-notice.md)** template with exact bibliographic references (arXiv ID, DOI, section/theorem).

## Independent Re-Implementations
If you independently re-implement any proof kernel (in Arb, Julia, Mathematica, Lean, etc.) and wish to link your verification repository from `audits/`, please open a Pull Request or Issue.
