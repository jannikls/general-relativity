# Kerr inner-horizon positivity and the reduced small-spin profile

Jannik Schilling · 31 December 2026

This archive accompanies the paper on one Maxwell field, one or three massless Weyl species and the optical graviton. The normalization, assumptions H1–H3, reconstruction, additional analytic estimates and numerical premises are in Sections II–V and IX–XIII. The two results have different domains.

* On the new closed spin interval $[2675/6037,18700/37469]$ the lower bounds for $G+P+NW$ are 0.553387 and 0.267387 in order of increasing species count. The join with the higher-spin cover gives 0.010339 and 0.009387 on $[2675/6037,1)$. The cap retains uniform divergence.
* For $\xi\ge 10^{156}$ the two reduced matter profiles are negative and the weighted full sums after multiplication by $\xi^3$ exceed 0.194200872 and 0.193525004. On $[0,1/2]$ only the indicated common rectangle in rank zero is enclosed with positive sign. The signed complement, the full sign at zero, crossings, a uniform physical small-spin limit and mixed positivity down to $240/601$ remain open.

## Check the archived certificates

Start in the directory containing **verify.sh**. Use Bash, standard Unix utilities, Python 3.11 or later with assertions enabled, and python-flint. The checks here used Python 3.12 and python-flint 0.9.0. Before running any scripts, check the ZIP against the separately distributed digest and the extracted files against **SHA256SUMS**.

~~~
sha256sum -c SHA256SUMS
bash verify.sh
~~~

On systems providing shasum, use `shasum -a 256 -c SHA256SUMS`. The verifier checks the manifest again. It reconstructs the closure list byte for byte, checks task identities and multiplicities, builds the 274-row inherited ledger, checks the cap arithmetic at both precisions, and independently reconstructs all 54 matter allowances and eight optical rows. It also recomputes 27 table rows and 384 angular panel records, checks the replay records and reads the numerical ledger of the printed paper. **checks/rejections.sh** intentionally provokes failures in temporary copies. The expected rejection messages precede the final success message.

Python optimization invalidates assertion-based checking. Explicit entry guards reject it. A negative task index cannot alias the last row, and the gain checks require every azimuth in the plan. The first 66 bands cover $m=2,\ldots,60$. The extended 126 bands cover $m=2,\ldots,120$. For the former the limiting zero-based polar panel is 191 at the equator. For the latter the limiting panel in all eight subdivisions is 2, $[\pi/192,\pi/128]$, near the pole. These minima concern lower bounds. The true flux minimum is unknown.

## Repeat numerical work

The following commands compile in a temporary directory, run there and remove it on exit. Use a compute server with FLINT 3 including Arb/Acb, MPFR, GMP and a C++17 compiler. The compiler defaults to clang++ and can be selected with `CXX`. Provide nonstandard paths via `CPATH` and `LIBRARY_PATH`. Use round-to-nearest, gradual underflow, no fast math and no fused contraction. The second argument is a worker count from one through four for configurable kernels. The optional inherited cap kernel always uses four workers.

~~~
bash checks/replay.sh core 3
bash checks/replay.sh gain 3
bash checks/replay.sh matter 3
bash checks/replay.sh levels 3
bash checks/replay.sh scattering 3
bash checks/replay.sh cap 4
~~~

* **core** repeats the 27 matter closings, the three partial profiles, two real contour faces and three complex tube bounds per spin, and the matching charge at 256 and 512 bits. **gain** repeats both optical lists at both precisions and checks the panel minima.
* **matter** is the long computation. It visits all 3,609 direct and 1,856 grouped tasks at their assigned precision and 192 vertical tasks twice. A and B suffixes in the task lists denote 256 and 512 bits. The archived replay split the direct tasks by index residues modulo ten, in three sets of sizes three, four and three. The supplied launcher combines them into a single run. Batch hashes therefore depend on partition and row order. Use the indexed comparisons. In the archived run 234 grouped values printed differently across implementations. The sum of absolute changes of upper endpoints was below $4.907\,10^{-14}$ before correction. Even twice this plus one unit in the last trillionth is less than the available margin. The direct and vertical payloads agreed. Investigate any changes in new runs before reusing a bound.
* **levels** repeats the three finite ladder calculations at 320 bits. The independent analytic allowance of $1.6\,10^{-9}$ per field enters separately. **cap** repeats the cap matter computation and combines it with the archived optical and photon band inputs.
* **scattering** additionally uses NumPy, SciPy, mpmath and SymPy. The recorded versions were 2.5.5, 1.18.1, 1.3.0 and 1.14.0. The independent four-column interior solution checks 30 cases across the three spins, with a determinant evaluation of the spin-reversal factor. The other tests cover 60 signed angular eigenvalue comparisons, nine exterior solutions, 12 angular normalizations, 120 individual squares at 60 points and nine reduced kernels. The exterior asymptotic truncation and the floating-point angular tests are diagnostics. They cannot establish scattering completeness or a uniform analytic estimate.
* **all** runs these six computations in sequence. The original task launcher in **src/worker.sh** is retained for source authentication. Use **checks/replay.sh** for an isolated run.

## Recheck the formal implications

Use Lean 4.37.1 through elan and an existing built Lake packages directory containing mathlib at commit `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf` and its dependencies.

~~~
bash formal/check.sh "$PACKAGES"
~~~

Set `PACKAGES` to the absolute path of that directory. The script builds all 19 modules from source with warnings fatal, checks the interface and witnesses and prints the dependencies of 24 new declarations in **Bridge** and 19 in **SmallSpin**. The allowed axioms are propositional extensionality, classical choice and quotient soundness. The 18 and 17 deliberately altered copies must all fail with source diagnostics. **records/formal.txt** retains the positive reports and the first diagnostic for each rejected copy. **records/formal.sha256** identifies the exact formal files. Neither numerical code nor identification of the physical fields is proved by these implications. Equatorial reflection extends the closed hemisphere to both poles in the physical argument.

## Publication checks

**records/publication.sha256** identifies the separate paper and submission archive. The paper uses REVTeX 4.2, mathpazo, Palatino metrics and the supplied bibliography style. Extract the source in a fresh directory, run pdfLaTeX, BibTeX on `manuscript`, then three pdfLaTeX passes. Two independent builds with TeX Live 2022 reproduced the listed PDF.

To compare the original PDF with the position-by-position ledger, use Poppler pdftotext 26.12.0. Other releases may order small text differently.

~~~
pdftotext -raw manuscript.pdf paper.txt
bash verify.sh paper.txt
~~~

**checks/pdf_values.py** accounts for all 2,662 occurrences of 551 distinct unsigned integer or decimal strings on 33 pages. It matches all 64 data lines in Tables I–VIII as whole signed rows, checks the main inequalities and chart endpoints in context, and derives the species totals, scaled floors and profile allowances. **records/numbers.tsv** records page, line, character column, token and source class. Line and column indices start at one. Numerical parameters of analytic estimates, small integers and indices, cross references, labels, dates, plot ticks and bibliographic numbers have separate roles. Superscripts sometimes concatenate with a base, as in `10156` for $10^{156}$. This is a transcription check. It cannot certify every analytic inference.

Run `python3 checks/figures.py` from this directory and typeset **balance.tex**, **latitude.tex** and **ladders.tex** with pdfLaTeX and TikZ to regenerate the three vector plots. The numerical inputs are the optical rows, **records/tables.txt** and **records/levels.txt**.

## Data and provenance

**data** contains integer job lists. **logs** retains the numerical payloads and relevant task and source hashes. **records** contains the further runs. The letters A, B and C in replay filenames label three independent machines using two architectures and FLINT 3.0.1 or 3.6.0. The six closings share their input tasks. **records/source-translation.txt** maps each historical digest to the public digest and filename for six headers with comments changed. **src/transcripts.py** checks these digests and follows local includes. The public Lean files use descriptive names. All compiled dependencies are external.

**predecessor** contains the 270 ordinary rows and four cap rows, the joined rational ledger, the cap closing data and code, and the ladder evaluator. The four inherited optical loss columns are also in **lean/Joined.lean**. Earlier full-mode integrations and the external proofs of the ladder allowances remain dependencies. The release includes the inputs used here and does not redistribute every predecessor archive.

**records/manifest-pins.txt** lists SHA-256 digests of the external manifests by role. The higher-spin union manifest is pinned to `914bdee34c4960ca690c5856a315d82f31799872c36476579270488353e82895`. The last two entries identify the original and corrected inputs before public naming and repackaging. To authenticate a separately supplied manifest, run `python3 checks/pins.py union "$MANIFEST"` with its path and then check that archive's entries. The internal manifest covers this public release separately.

For related work see Section I and **records/references.bib**, including the distinct Kerr scalar mode and flux calculations, McMaken and Hamilton's higher-spin spectra in Fig. 12, the fermionic and bosonic Unruh-state analyses and Canli's scalar-axis preprint of 30 December 2026. These works supply context for the observables and assumptions.
