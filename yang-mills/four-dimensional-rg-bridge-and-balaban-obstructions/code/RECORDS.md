# Record formats and cross-checks

All transcripts are whitespace-separated. The two main programs begin with the precision and end with PASS. For a field of the form `name=[a,b]e-p`, the interval is the closed interval from a to b multiplied by ten to the negative p. Different fields use different decimal scales. The full input and output digests appear in `runs.json`.

## Reduction

In `reduction/logs/arb512.log` and the corresponding 256-bit file the main fields are as follows.

| Row | Meaning |
|---|---|
| Taylor | Logarithm of the relative-error base in the symbolic enclosure |
| G | Side or inf, then the leading determinant coefficient |
| AF | Scalar crossing, one-loop change, excess over one quarter, difference at scale three halves and the large-side cost fraction at ten |
| U | Side, energy gap, lower and upper bounds on the limiting first-step comparison |
| flux | Side, integer flux, reduced pair count, plaquette deficit and signed Rayleigh quotient |
| flow | Group S or A, ten times the input coupling, depth, three coefficients, optional drift magnitude and sign, then the omitted-mass bound relative to the fundamental |

S denotes SU(2) and A denotes U(1). A positive scientific decimal y in a flow field gives the interval y times one plus or minus ten to the negative 42. For the last field take the upper endpoint when using it as a bound. Its value describes the numerical majorant. The true tail can be smaller. The program checks the relative tail test independently. There are 41 inputs per group, each with its initial state and ten further states. The optional single-input mode of the executable takes a decimal coupling after the precision and assigns index minus one.

## Bridge

In `bridge/logs/arb512.log` and its 256-bit counterpart, group 1 denotes SU(2) and 0 denotes U(1). A start row contains the actual input coupling, its matched fundamental and the benchmark. Each step gives the new coefficients, partial odd and positive even masses, a rigorous omitted-mass cap and the scalar of the fourth power before convolution. Stop fields give the first fundamental and center-test depths and the certified all-label comparison for the non-Abelian run. Zero is a sentinel for no recorded crossing. The four equal-mean pairs give 151 positive-depth records. The group label and input of a step are inherited from its start row.

Planar rows compare the two-dimensional gluing expressions. The tiny, path, retained, gauss and exact4 records describe the pressure bracket, insertions, endpoint check, path quadrature and endpoint loss on the side-two torus. The transfer records give bounds with one-sided errors. The last two lower endpoints leave the sign at the largest tested coupling open. Rates and area give window checks and log upper bounds on the odd fraction. A positive logarithm is a valid but vacuous bound when the prefactor is large. Staple, cell, break, gain and coupled records pertain to the two open fibers. Weak and saddle record the coarse-to-fine ratio of leading coefficients, the signed difference and the folded interior derivatives. Match and maxwell belong to the separate harmonic control. Slide checks actual center changes on face words.

## Independent computation

The independent transcripts have no precision header. The grid rows use the same group and input keys as the reduction records but contain the signed drift as a single field for positive depths. An input, step or entry key uses the group followed by ten times the paired SU(2) coupling. The step fields are the fundamental, next two coefficients, partial odd mass and partial even mass. The five fields have relative error below ten to the negative 22. Other printed real approximations have relative error below ten to the negative 45. Integer keys and counts are exact.

The two arithmetic precisions agree on every enclosing predicate. They give slightly different last digits for two independent circle drifts at the tenth step, for couplings 18.5 and 20. Both pairs of intervals overlap. The supplied comparison program checks the row keys and overlap rather than rounding the files to force equality. Each main program agrees across precisions after the precision line is removed.

## Formal records

The two short JSON lists in `lean/` contain declaration names, original statement fragments and replacements. Each receipt records source digest, version, library revision, compiled object size, axiom reports and one diagnostic per independent process. The mutation test keeps the original declaration available for its later users and inserts the renamed edit before it. A nonzero process status alone is insufficient. The first error must originate within the edited proof. The checker verifies the exact source digest of each edited module and rejects unrelated system failures.
