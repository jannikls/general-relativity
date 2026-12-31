# Record of verification

Jannik Schilling · 31 December 2026

## Source lineage and corrections

The initial and corrected research trees each contained 42 records under a SHA-256 manifest. The correction was applied to an isolated copy. It changed ten notes, eight programs or dispatchers and the manifest. The public tree uses fresh transcripts, public filenames, portable SSH settings and a new exact inventory. These historical digest commitments identify the inputs to that transformation.

| Object | SHA-256 |
|---|---|
| Original research manifest | 142519b30b6c68d01f078b404b97752eee60ccdd6b1228ffd0422e1f6e620360 |
| Supporting verification manifest | 3486469df65d9fe0cd21b31568ee0007b5fd2440cf033d9443a107a5b243ed36 |
| Corrected research manifest | 5d587636df076a57b7759e7b2fdbc4a2bb14c3f427e7bb0620f453f3642914c4 |

All nine table files, the theorem source, Lean substitutions and C++ source are byte-identical to their research inputs. The primary profile, constants and optional optimization programs are byte-identical to their corrected versions. Machine-specific settings and external note references have been removed from the other drivers. Each transcript identifies a role. Actual host names and random scratch names were replaced during packaging. The original host labels were insufficient to identify the machines that ran the programs. The numerical results reported here come from explicit SSH sessions. The role substitutions preserve the mathematical output.

The checks reject disabled Python assertions, enforce an exact declaration and file count, verify the three standard axioms declaration by declaration, test both endpoints for the larger-spin estimate, compare both mass ratios at the split, and check the exact bin total, height, loss, return sum and bootstrap thresholds. The earlier exploration cost is marked heuristic. The geometric notes specify the matter assumptions, axial normalization, compactness selection, graph-energy sign, two cutoff passages, generic endpoints, one-sided deficit and downward rounding.

## Results

| Check | Result | Evidence |
|---|---|---|
| Three hosts, two programs, two precisions | 12/12 | [A](logs/studio.profile), [B](logs/nodeb.profile), [C](logs/nodec.profile) and the corresponding constants transcripts |
| Alternative monotone covering at 192 bits | 18/18 | [Full axis](logs/nodec.independent) |
| Scalar and series checks | Passed | [Rational bounds](logs/nodec.bounds) and [real series](logs/nodeb.jump) |
| Lean 4.37.1 | 76/76 | [Axiom reports](logs/formal.lean) |
| Unchanged Lean controls | 18/18 | [Positive run](logs/formal.controls) and [mapping](logs/lean-mapping.log) |
| Changed Lean blocks | 18/18 rejected | [Diagnostics](logs/formal.mutants), with two errors for one substitution |
| Numerical mutations | 21/21 rejected | [Two positive controls and negative cases](logs/nodec.negative) |
| Optimized Python with a damaged header | 2/2 refused | [Guard test](logs/nodec.guard) |
| C++17 first variations and hulls | 9 and 3 passed | [Resolution study](logs/nodec.cpp) |
| Changed C++ programs | 3/3 rejected after compilation | [Flux](logs/nodec.mutant-flux), [hemisphere](logs/nodec.mutant-w1) and [hull](logs/nodec.mutant-hull) |

The old unguarded constants program could print success on a 0.641 header substituted for 0.6401 under optimized Python. The corrected programs stop before accepting input in that mode. New negative cases target the earliest relevant strengthened test. In particular a changed last bin now fails the exact sum. A rejected script alone does not establish mathematical falsity of the changed statement.

## Printed numbers

The index contains 2,317 tokens with 3,921 digits on 30 pages. It includes page numbers, displayed equations, figure labels, table entries and references. Using pdftotext in raw order, a token is a digit run with optional further dot-separated digit runs. Signs and mathematical operators are outside the token. For independent comparison, pdfTeX output tracing supplied the T1 and OT1 numerical glyphs of the shipped page boxes, with each included figure replaced in order by its own traced glyph stream. The traced and ordinary builds gave identical bytes. Each token was checked against its contiguous page span, preserving interior dots and exhausting the stream. The two numeric offsets in the index are one-based and inclusive within this stream. Default and layout extractions also matched page digit inventories.

Eight extracted runs concatenate a base with its superscript. The reading column separates these with a caret. These occur on pages 16, 19 and 24. This check establishes printed transcription and coverage. Validation of the finite inequalities uses the separate numerical certificates above.

The 1973 area comparison and the spin refinement are distinguished in the paper. The October 5, 2026 OpenAI comparison would give stronger conclusions on the common domain if its inputs and proof hold. Its validity and the full extent of inclusion at weaker end decay are outside this verification. See the [literature comparison](notes/PRIORITY.md) for precise caveats.

