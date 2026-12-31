# Stability-Dominance Incompatibility of Neutral Four-Dimensional Constrained Thermal Doubles at the Standard-Model Page Time

Jannik Schilling

**At the model Page point, every neutral thermal double with nonnegative fixed-volume graph Hessian loses to two cigars if the connected advantage is at most the disconnected outgoing second Rényi entropy.** This compares real positive weights. Absence of graph descent is an additional selection criterion. The sign of a real quadratic form alone does not select a gravitational integration cycle. Smooth real vacuum fillings with two or more standard asymptotically flat ends are excluded by a separate geometric argument. The full radiation-sewn problem remains open.

The closest precedent is [Di Ubaldo, Iliesiu and Maskalaniec](https://arxiv.org/pdf/2611.33415). Their thermal volume-constrained construction supplies a concrete geometry whose action, stationarity and stability can be tested. The [literature discussion](PRIORITY.md) distinguishes that problem from the radiation swap. The calculations here use four-dimensional fields and geometries. No JT or holographic dictionary is assumed.

## Where the test fails

Write \(R=2GM,\ B=\pi R^2/G,\ x=b/R,\ \beta=4\pi R\). At massless SM plus graviton model age **0.510261893988**, the outgoing von Neumann entropy equals B. Reintegrating the greybody problem for the second Rényi entropy gives **\(S_2/B=0.290162545458\)** there. It costs \((16x/3-2)B\) in subtracted Einstein action to replace two regular black hole cigars by the neutral double. The cost and the first spherical frequency coefficient have incompatible requirements.

| Test at that age | \(b/R\) | Consequence |
|---|---:|---|
| Give the connected channel all of \(S_2\) and force equal weights | 0.429405477273 | Four negative real directions on the full graph space, two if restricted to reflection-even graphs |
| Require no negative graph direction | at least 1.154700538379 | Excess after full gain at least \(3.868240325898\,B\) |
| Also match the Schwarzschild mass on each exterior | 1.5 | Gravitational excess \(6B\), first shape eigenvalue \(11/16\) in the stated units |

The fixed-volume branch has a **strictly positive released action slope**. Even the formal equal-weight radius is no stationary radius of the released Einstein problem. The [perturbation criterion](NEXT_LEMMA.md) shows how large a combined change of the action or stability would be needed to evade a weaker exclusion.

## Conditional crossing map

For positive constant cost \(cB\), if the matter advantage equals the full outgoing \(S_2\), the weights coincide at \(S_2/B=c\). The free radiation model gives \(k_2=0.476067234326\) units of second Rényi entropy per unit decrease of B. The age at equality is \(1-[k_2/(k_2+c)]^{3/2}\).

| Prescribed comparison | c | Age as fraction of lifetime |
|---|---:|---:|
| Area-cost example | 1 | 0.816834688887 |
| Minimum with nonnegative graph Hessian (two zero directions) | \(32/(3\sqrt3)-2\) | 0.967076779540 |
| Equal ADM masses | 6 | 0.980068709714 |

At the last equality \(S_1/B\simeq20.67806508428\). These numbers are tests of a specified cost and state model. A connected determinant could change both cost and stability. No radiation-sewn saddle, integration-cycle weight, or continuation to one replica was inferred. The [exchange derivation](EXCHANGE.md) gives the exact normalized inequality and two counterexamples to identifying it from the supplied entropy alone.

## Independent controls

* [Geometric obstruction and smooth solutions](GEOMETRY.md) give the free-end index proof, the thermal three-form solution and the full Giddings–Strominger action \(3\pi^2 b^2/(4G)\). Conversion to a charge requires an explicit flux normalization. At fixed nonzero thermal three-form flux, disconnected source-free cigars violate Stokes' theorem.
* [Constrained actions](JUNCTIONS.md) include magnetic and neutral exteriors, a direct double and compact cores for \(n\ge3\). The wall multiplier, or the additional constraint on the core, is essential.
* [Quadratic analysis and GPY](SPECTRUM.md) give a complete angular shape spectrum on a restricted space, fixed-charge axion sign checks and a radial Schwarzschild certificate. The single cigar has \(I_1=\beta^2/(16\pi G)\). Using [the radial master equation](https://arxiv.org/pdf/0706.1555), the negative eigenvalue is \((GM)^2\lambda=-0.19191426252302510733600\) to the digits shown.
* [Four derivatives](EFT.md) separate a completed Euler weight from a Weyl Hessian. Neither an obligatory sign of the physical turnover shift nor a new fatal physical mode follows with unspecified Wilson coefficients and wall resolution.


## Reading the evidence

[Results](results.csv) gives outward bounds on 53 quantities. The checker reconstructs the table exactly by directed rounding of the archived 256-bit endpoints. The 512-bit calculation must overlap each interval. The first seven rows concern the radial boundary-value problem. [Mode data](inputs/modes.csv) and [radiation rates](inputs/rates.csv) give the one-copy comparison intervals. In the rates file, smg includes gravitons and beta denotes the entropy-to-area-loss ratio. The period is a separate geometric parameter. The [printed values](records/printed.csv) list signs, decimal shifts, rounding rules, scaled intervals and multiplicities for the quantitative comparisons. The coefficient 0.104992593863133 in the second Rényi rate is a representative inside its enclosure. The uncertainty does not determine every displayed digit of that coefficient.

The evidence separates the analytic scattering estimates, finite interval calculations and formal implications. The Lean file proves conditional mathematical statements. It takes the physical hypotheses and numerical bounds as inputs. The geometric, radiation and spectral notes document the assumptions needed to apply them.

## Checking the archive

Run these commands from a new extraction. The record check uses Python 3.12 and SymPy 1.14. The compiled check also needs a C++20 compiler with address and undefined-behavior sanitizers, FLINT 3 with Arb, MPFR and GMP, including the headers. The default compiler is clang++. Set CXX to select another compiler.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B replay.py
python3 -B replay.py --build
~~~

The first Python invocation checks the inventory and the archived evidence. It checks symbolic identities, the graph and matter counterexamples, the two precision levels, the independent radial bracket, the proof transcript and the decimal ledger. The second invocation also compiles and runs the radial, reference summation and final comparison programs from stored wave records at 256 and 512 bits. For each program and precision it compares optimized and sanitized output. Five deliberate changes test rejection of missing band, infrared, ultraviolet and angular-tail inputs and an incorrect Page interval. These checks do not regenerate the expensive scattering or Lean transcripts.

## Regenerating the wave and radial records

Use a separate working copy of the archive for these steps. The commands create local binaries and intermediate files. Run the two wave scripts sequentially. Each schedules at most four concurrent single-threaded jobs. The reference computation has 37 explicit partial waves and four angular tails per precision. The purity computation has 29 explicit partial waves per precision and compares optimized and sanitized runs. The remaining contributions use the one-copy majorants described in [the exchange calculation](EXCHANGE.md).

~~~sh
(cd cpp && bash run_reference.sh) > records/reference.txt
(cd cpp && bash run_bands.sh) > records/bands.txt
(cd cpp/radial && bash run.sh) > records/cubic.txt
python3 -B replay.py --build --save
~~~

The RUN headers give precision, twice the spin and angular index. In the shipped reference transcript an underscore separates the barrier label from its index. The reader accepts either spelling. The save option skips the original inventory check and writes regenerated gpy, sum and check transcripts. Enclosures made with different library builds are compared by overlap. The original inventory applies only to the unmodified distribution.

## Regenerating the formal checks

Use a working copy with Lean 4.37.1 and a built Mathlib checkout at revision 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. Let MATHLIB denote that directory and let LEAN_PATH include the built library and its dependencies. From the archive root run

~~~sh
(
  set -e
  cd lean
  export LEAN_PATH="$PWD:$LEAN_PATH"
  python3 -B prepare.py
  git -C "$MATHLIB" rev-parse HEAD
  bash prove.sh
) > records/proofs.txt
~~~

The first part of the transcript covers 30 theorems with warnings fatal and reports their axioms. The TESTS section intentionally shows failed proofs for 40 changes. The transcript checker requires an error within each changed proof and rejects missing declarations, parse failures and timeouts. To check a regenerated transcript without overwriting numerical records, run python3 -B replay.py --save in the working copy.

## Manuscript and figures

The figures directory contains three TikZ sources and a shared preamble. Run pdfLaTeX twice on each of age.tex, radius.tex and sections.tex from that directory. The manuscript source distribution separately supplies all three finished figures, the bibliography and its style. The manuscript uses REVTeX 4.2, Palatino and mathpazo with the FPL fonts. From the extracted manuscript directory run

~~~sh
pdflatex -halt-on-error manuscript.tex
bibtex manuscript
for pass in 1 2 3
do
  pdflatex -halt-on-error manuscript.tex
done
~~~

To reproduce the numeric check, set PAPER to the absolute path of this completed build and run the following from a fresh working copy of the data archive. Use Poppler's raw text order. The check is specific to the published source, cross-references and pagination.

~~~sh
cp "$PAPER"/manuscript.tex "$PAPER"/manuscript.aux "$PAPER"/manuscript.bbl .
pdftotext -raw "$PAPER/manuscript.pdf" raw.txt
for name in age radius sections
do
  pdftotext -raw "$PAPER/figures/$name.pdf" "$name.pdf.txt"
done
python3 -B checkpdf.py
cmp printed.csv records/printed.csv
~~~

The check reconciles all 1,961 digit strings and decimal tokens as a multiset against the typeset source, numbering, bibliography and figure labels. It separately checks 71 occurrences of 65 reported values against the enclosures and classifies other decimals such as axis labels, equation references and quadrature parameters. Token coverage alone cannot establish the validity of an analytic argument.
