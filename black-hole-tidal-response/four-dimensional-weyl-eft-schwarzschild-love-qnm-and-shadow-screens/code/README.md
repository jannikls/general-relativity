# Schwarzschild response in a three-operator Weyl theory

Reproduction files for Jannik Schilling's study of first variations at fixed ADM mass. The paper gives the analytical hypotheses, proofs and bibliographic details. The two exact zero entries in [the frequency table](shifts.md) follow from polar symmetry on the spherical background.

## Numerical and symbolic calculations

Use a fresh extraction. The reference environment is Python 3.12.3, python-flint 0.9.0 (FLINT 3.6.0) and SymPy 1.14.0. Use the same versions for byte comparisons. From the directory containing this file run

```sh
sha256sum -c SHA256SUMS
python3 -B src/verify.py
bash replay.sh
```

Set PYTHON to an absolute interpreter path if needed. The first command checks the files against the enclosed manifest. As with any unsigned manifest, obtaining the archive digest through a trusted channel matters. The second command checks the inventory and the recorded results. The third recomputes them in temporary storage, including regeneration of the rational operators. It needs no network. Do not write logs into the extracted directory. The consistency check rejects unexpected files. Normal mode is required. Each assertion-bearing program rejects -O and -OO. The fault tests use separate copies.

* The spherical Euler calculation is in src/background.py. For each of twelve combinations, src/variation.py verifies the tensor and normalized wave equations and src/extract.py extracts the correction from the bare field. The latter uses the analytic formulas in src/operators.py for comparison after extraction. The checks use symbolic angles for the residuals. The independent contractions and operator reductions in checks/bianchi.py and checks/reduction.py share parts of the reconstruction. The latter also runs checks/exact.py, which integrates in reciprocal radius.
* The static integral, overlap limit and logarithms are in src/static.py and src/running.py. The continuation in angular order is an analytical input. The three tests of printed expressions concern only Eqs. (3.12), (3.27) and (5.58) of arXiv:2606.07070v3 in the specified field. They do not determine what was used for flux calculations.
* src/spectrum.py and src/joint.py compute the minimal branch at index 14400, the adjoint variations and the Gram estimate. checks/spectral.py starts at 16384, uses a Cauchy estimate, transposed filters and positive principal minors. Both use the same interval library and rational operators. At 256 and 512 bits each component must lie strictly inside the indicated rounding cell. The full 70 lines of joint output are in evidence/joint.log. The command `grep -E '^(GRAM|CONVERSION|M87 )' evidence/joint.log` selects six summary lines, three per precision.
* src/screens.py treats published decimals as fixed inputs. checks/data.py independently enumerates the feasible vertices with rational numbers. The endpoints have no assigned joint coverage. Imaging endpoints lie outside perturbative control. The calculation does not measure a two-mode splitting or a cutoff.
* checks/negative.py changes one input or test at a time and requires rejection in all three modes. It also checks the optimization guard before injecting faults. Scripts that generate files run only in the temporary copy during replay.

## Optional input refresh

The 48 rows in src/kerr.json come from the public tables of P. A. Cano, L. Capuano, N. Franchini, S. Maenaut and S. H. Völkel, [arXiv:2409.04517](https://arxiv.org/abs/2409.04517). The extract records the per-file URLs, revision and original digests. With network access, run `python3 -B src/fetch_kerr.py | cmp - src/kerr.json` with shell pipefail enabled. It checks the complete serialized extract. To regenerate the three reference general-relativity frequencies use `python3 -B src/gr_kerr.py | cmp - evidence/gr_kerr.log` with qnm 0.4.4, NumPy 2.4.6, SciPy 1.18.1 and Numba 0.68.1. This optional floating-point comparison is separate from the Schwarzschild enclosures.

## Formal verification

Use Lean 4.37.1 and a built mathlib v4.37.1 (revision 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf). Set MATHLIB_ROOT to the absolute directory of the prepared Lake project containing mathlib, or supply LEAN_PATH with the absolute library paths through your existing environment. With lean and lake on PATH, run the following in a fresh shell from the archive root.

```sh
set -eu
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp lean/* "$work/"
(cd "$work" && bash mutate.sh > mutations.log)
cmp "$work/accepted.log" evidence/accepted.log
cmp "$work/mutations.log" evidence/mutations.log
```

The baseline reports dependencies for 62 declarations. The tests change 24 statements individually and check the location of the first compiler error. The formal statements cover implications of defined response maps. They assume the coefficients. Action variation, differential equations, spectral enclosures, the quantitative splitting bound and observational inputs lie outside the formal proof.
