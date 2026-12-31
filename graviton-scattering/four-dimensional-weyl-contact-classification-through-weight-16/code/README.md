# Weyl contacts in four-dimensional gravity

Jannik Schilling, December 2026

These files accompany *Complete Zero-Kernel Weyl Contact Classification Through Sixteen Derivatives (220/220 Directions) and Fourth-Power Plane-Wave Screens in Four-Dimensional Gravity*.

## Scope

All coefficients live in the first-multiplicity, on-shell vacuum quotient. Both complete evaluations have rational rank 220 at weights 8, 10, 12, 14 and 16 combined. At weight 16 the restricted plane has rank 140 of 148. Sequential exclusion reaches 135 before the seven-field pair must be removed to use the next five tests. The eight additions have three free weak legs and balanced degree four. They are extra equations. The 66 five-field coefficients through 16 are included in the 220. At 18 there are 86 five-field and nine four-field columns tested out of 528 total.

Metric rigidity requires Einstein normalization, separate exclusion of the two weight-six cubics, identification of a first contact and a degree bound of three or the corresponding augmented equations. Two polarizations alone do not provide these assumptions. The common conserved flux and local transport reduction need a separate physical derivation.

## Reading the data

* `screens/data/counts.tsv` contains both helicities and empty sectors. E0 through E4 are unsigned exterior grades. Alternate the signs to obtain the dimension. `ranks.tsv` includes the signed weight-16 block determinants.
* In `operators.tsv` each edge is an oriented pair of zero-based single digits. Retain the orientation. Sum over all assignments of like legs, including repetitions, with no factorial division. The two incidence numbers differ by four. A dash is the empty product.
* In `probes.tsv` the first two bits are hard and one denotes undotted. Each soft entry contains the two spinors in physical order. On the ordinary chart use the two rows u,v of the negative soft momentum sum. Supply hard pairs ((1,0),u+Kv), ((-K,1),v). The raw index is the balanced power minus four times the first bit minus the second bit in parentheses, i.e. e = d - 4(h0-h1). On a dual chart exchange the spin groups before constructing the pair, exchange back afterwards and reverse the shift.
* `fourth.tsv` and `augmented.tsv` have 148 columns each in the operator order. Select the matching row by name. The eight rows marked added in the probe table complete the restricted rows. The compact `screens.json` holds 42 nonempty representatives from weights 8 through 16. The key `old` in an augmented block gives the retained prefix length. Replicate a non-self-dual sector by exchanging spin groups.
* `screens/lean/Matrices.lean` stores inverse numerators U by rows and evaluation matrices V by columns. D is the positive integer scale in UA = D I. There are 84 such identities, 34 at weight 16. `screens/logs/export.log` records the full signed integers.
* `planes/RESULTS.tsv` indexes 48 nonempty representatives per seed. The two graph choices differ from each other and from the full evaluation basis. In those JSON files D is the sector dimension. The tags generic, growth and legacy refer to unrestricted values, restricted forbidden coefficients and the general degree-five cutoff at weight 14. The last column of the summary applies only to that cutoff. Empty sectors are listed in the character data.
* `receipts/seed37.log` and `receipts/seed73.log` are independent reconstructions on different machines. Each includes the signed full determinants and five prime comparisons. `receipts/arithmetic.log` includes both reconstructions with the symbolic and robustness checks. `receipts/formal.log` lists axiom dependencies and the additional negative tests. The two subordinate log trees include the full supplied rejection diagnostics. Repeated transcripts do not add new tests.

## Reproduction

Unpack on a computation host. Use Bash, standard Unix tools, a C++17 compiler and Python 3.12 with python-flint 0.9.0 and SymPy 1.14.0. The independent computation also replicated with Python 3.13. Set PY to the absolute path of the Python interpreter, or let it default to python3. Set CXX if needed. The scripts use one arithmetic thread. Each command runs in a new temporary directory removed on exit. Run from this directory.

```sh
shasum -a 256 -c SHA256SUMS
bash verify.sh algebra
bash verify.sh cross
bash verify.sh challenges
```

Algebra rebuilds the two plane searches, operator tests, character counts, graph tables, determinants, symbolic obstructions, proof inputs and modular results. Cross uses independent permutation traces, signed integer extraction, fraction-free elimination and exact products of the inverse data, followed by free-slope and free-jet identities. Challenges checks rejection of optimized Python, changed counts, a modified entry, a trailing token and a composite modulus. C++ checks remain active with -DNDEBUG. The program regenerating a search may depend on the indicated software versions. The independent evaluation of saved inputs does not depend on repeating the search.

For formal verification use Lean 4.37.1 (commit 6be762c4573d467cf3159beda61a8e74cc269a36) and a built Mathlib environment at commit 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. Use the same compiler and libraries for every module. The driver accepts an absolute LEAN executable path and absolute library directories in LEAN_PATH. For example, from a compatible Mathlib project, use the absolute path of the extracted driver below.

```sh
lake env bash /path/to/verify.sh formal
```

The driver adds the local working directory to the import path. It checks 111 and 500 named theorems with their exact axiom lists. The supplied 38 and 64 changes are rejected, as are 4 additional number changes and 84 independent increments of inverse scales. Rejecting a modified statement with its former proof does not by itself prove the negation. The larger numerical group uses direct kernel decisions. Exact transcript comparisons use the listed Linux compiler build. No compiled libraries are distributed.

The formal calculation verifies finite ranks, integer identities, geometry predicates and conditional implications. Polynomial evaluation, the interpretation of characters, the proof for all aligned points and the physical comparison have separate arguments in the paper. Ball arithmetic supplies redundant checks.

## Counting precedents

For equations of motion and integration by parts see Henning, Lu, Melia and Murayama (arXiv:1512.03433 and 1706.08520). The chiral Weyl calculation builds on Ruhdorfer, Serra and Weiler (1908.08050). Related bases include Li et al. (2305.10481), the gravity-extended Standard Model basis through dimension twelve of Harlander, Kempkens and Schaaf (2305.06832) and AutoEFT (2309.15783).

The four-field series of Dutta Chowdhury, Gadde, Gopalka, Halder, Janagal and Minwalla (1910.14392) sums to (3x^8 + 3x^10 + 5x^12 - 2x^14 - 2x^16)/((1-x^4)(1-x^6)). The coefficients through weight eighteen are 3, 3, 8, 4, 9, 9. The first five cover 27 of the 220 directions. No priority claim is made for these counts, the counting method or hard-pair probes.
