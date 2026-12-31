# Delayed copies and post-merger diagnostics in GW250114 and GW150914

Jannik Schilling • 31 December 2026

This companion to *Blind-calibrated delayed-echo limits, ringdown onset sensitivity, area-law consistency, and polarization diagnostics in public GW250114 and GW150914 strain* contains the fixed analysis, compact results and validation programs.

**No delayed-copy excess.** The paired maximum has empirical rank 432/1,025. The conditional 90% strain endpoints are 0.12803 and 0.57085 in event order GW250114, GW150914. At a first-copy amplitude of 0.10 the recovery counts are 668 and 11 of 1,024. The empirical comparison includes a background score of 509.779 outside the main horizontal scale in Fig. 1. Strong adjacent correlations, variation over time and residual 60 Hz power limit the interpretation of nominal coverage. See [calibration](CALIBRATION.md) and [prior analyses](PRIORITY.md). Converting the endpoints into microscopic reflectivity requires a propagation and barrier model.

The two-mode fit imposes Kerr frequencies and has pronounced start dependence. Full-signal joint area ratios and independent products of separated marginals use different information. Both circular signs occur in the stated inversion. These checks supply no independent spectral test, parity claim or horizon-memory observation.

## Verify the compact record

Use a fresh extraction. All commands are relative to its root. SHA256SUMS covers every member except itself. The offline verifier needs Python 3.12 and NumPy 2.6.0. Use a separate environment outside this tree. Run with assertions enabled.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B code/verify.py
python3 -B validation/challenges.py
~~~

The verifier reconstructs the seeded key, checks the plan and code digests, links zero injections to saved open scores and verifies thresholds, recovery counts, ranks, delay envelopes, remnant grids, boundary counts, area arithmetic and selected sky controls. The challenges deliberately corrupt five temporary copies and require rejection. The recorded raw batch digests describe the original floating-point batches. A fresh replay may change low bits of the waveforms and scores. The keys, winners and discrete conclusions are reproducible. The hashes cannot establish historical ordering. A resumed calculation already knew the echo result.

The program cannot regenerate the full area and sky counts from the small extracts or derive cell radii from trial maxima. The full calculation uses the public releases.

## Recover and replay the numerical inputs

[PROVENANCE.csv](PROVENANCE.csv) gives byte counts, SHA-256 values, source URLs and the public OSDF strain mirror. [data/inputs.csv](data/inputs.csv) adds the six frozen discovery records, original repeat fields and Zenodo MD5 values. The files are from [GWOSC](https://gwosc.org/osdf/), the [GW250114 release](https://zenodo.org/records/16877102) and the [GWTC-2.1 release](https://zenodo.org/records/6513631). GWOSC data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The program uses a reweighted NRSur7dq4 series and a mixed cosmological-prior series. The separate inspiral and remnant areas come from the GW250114 release. Credit for the observations, metadata and parameter samples belongs to the LIGO Scientific Collaboration, Virgo Collaboration and KAGRA Collaboration. The derived processing and interpretation are the author's responsibility.

Install requirements.txt in a Python 3.12 environment. The full calculation also needs curl and several GB of temporary storage. The replay driver creates its own scratch space and refuses to overwrite an existing output directory.

~~~sh
python3 -m pip install -r requirements.txt
python3 -B reproduce.py --osdf-first --out ../replay
~~~

Omitting the mirror preference tries the GWOSC archive first. Strain requests can fall back to OSDF and named replicas. Zenodo file requests can use the API or record download. Partial responses are discarded. The optional switch --live also requests fresh API metadata and requires exact agreement, including serialization. Default operation uses the archived metadata. The replay fails if no verified copy is obtained. Temporary rate limits and service interruptions can prevent acquisition.

For an offline replay with the seven verified files already held under the basenames in the manifest, use the cache option. For example, with the cache in a sibling directory called inputs, run

~~~sh
python3 -B reproduce.py --cache ../inputs --out ../cached-replay
~~~

Run the driver in normal Python mode. Internal stages rely on assertions. It calls catalog preparation, generation, blind scoring, decoding, open scoring, ringdown, areas, polarization, stress checks and verification. The results directory contains paired maxima, per-cell envelopes, blind records, reference fits, profile grids, trial powers and compact sky extracts. The data directory contains the timing records, masks, PSDs, selected epochs and inspection subsets. The locked common routines include an unused event definition. Only the two named events enter this study.

## Independent calculations

Use a separate disposable extraction and the same environment. The following sequence fetches the seven verified files into raw and then uses them for independent calculations. These validation programs share the waveform library and detector constants. They read the supplied results as comparators. They do not import the primary scoring code.

~~~sh
python3 -B code/inputs.py
python3 -B validation/independent.py
python3 -B validation/secondary.py
python3 -B validation/blocks.py
python3 -B validation/line.py
python3 -B validation/tones.py
python3 -B validation/tones_untapered.py
python3 -B validation/parts.py
python3 -B validation/event16.py
~~~

The last two commands read high-rate event chunks by HTTP range into pieces. They require live replica availability. They compare two downsampling filters and substitute only the event windows with the native lower-rate calibration. The full backgrounds use the four pinned 4 kHz objects. The untapered tone experiment is a deliberately retained failed sensitivity control. Neither tone treatment changes the primary results.

[Reproduction record](certificates/reproduction.txt) contains the cross-platform comparisons and numerical output of the separate calculations, including successful byte ranges. Absolute and relative tolerances in the cross-platform table comparison were each 0.000002. Range hashes cover pieces only. The table and figure summaries in the paper refer to the original compact products.

## Arithmetic and print checks

With python-flint 0.9.0, run the following additional check.

~~~sh
python3 -B validation/rounding.py
~~~

It checks a polynomial identity for Kerr area, and uses 160-bit Arb arithmetic on the saved decimal projections to check all 5,910 cell endpoints, unique maxima, reported rounding, ratio, recovery and ranks. See [output](certificates/rounding.txt). This check conditions on the serialized projections and response. Its intervals do not include waveform errors, input calibration uncertainty or departures from exchangeable noise.

To check the typeset edition with the matching PDF and bibliography file from the source distribution, run

~~~sh
pdftotext -raw ../manuscript.pdf ../text.txt
python3 -B validation/printed_values.py ../text.txt ../manuscript.bbl > ../values.csv
cmp ../values.csv certificates/printed_values.csv
~~~

The reading-order check is specific to the distributed edition and Poppler text extraction. It compares all 1,428 digit tokens by page and position, including numbers embedded in names. It regenerates numerical results from tables and the independent record, checks figure scales, constants and structural indices against their specified sequences, and matches reference digits to the bibliography. Thousands separators are removed, joined positive powers and interval endpoints are separated, and signs are operators outside the magnitude tokens. It does not evaluate the physical validity of a model or the claims of cited works.

## Figures

From plots, run pdfLaTeX on echo.tex, onset.tex and geometry.tex with TikZ and Palatino available. The included survival.tex contains the ordered coordinates of the off-source curves in figure units. The off-scale point is marked separately. The source distribution contains the compiled vector figures.

Neither the strain objects, the parameter archives nor third-party papers are bundled here.
