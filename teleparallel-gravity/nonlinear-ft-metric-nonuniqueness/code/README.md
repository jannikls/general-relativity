# Exact smooth vacuum metric non-uniqueness in nonlinear teleparallel f(T) gravity

Jannik Schilling

This companion contains the experiment sources, numerical records, vector figure sources and a standalone Lean project. It uses no files from a separate research repository. The typesetting source of the paper is in the separate preprint archive.

## Reproduce the experiments

In the extracted directory use Python 3.12 with the versions in `requirements.txt`. A virtual environment is optional. For a new environment on a Unix system run

~~~sh
python3.12 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -Bu replay.py
~~~

With the packages installed the default run is offline. It verifies the internal manifest, validates the recorded Lean transcript, runs all seven experiment programs in fresh processes, compares the full outputs with the supplied records and checks Table I to its printed precision. Run with Python assertions enabled. The numerical records were made with CPython 3.12.0. Platform-dependent changes in low-order digits or expression printing can cause an exact text comparison to fail. In that case consult the reported difference and run the named program separately.

## What the tests measure

| Program | Calculation |
| --- | --- |
| bounds.py | Rigorous arithmetic for selected inequalities in the radius, lapse, clock, cone and large-turn estimates |
| check_regular.py | Independent symbolic action rows on regular sheets and the switch principal term |
| class_check.py | Rotated and static rows, angular controls, clock and profile identities |
| symbol_check.py | Parity blocks, secondary condition, constraint and coordinate maps, growth algebra |
| precision.py | Six signed turns at 128 decimal digits with the quadratic sign reversed as a control |
| experiment.py | Raw density differentiation and 102 point tests, with 61 negative controls, shift, clocks, curvature, tensor decay and angular calculations |
| check_exterior.py | Independent 448-bit FLINT/Arb tests including signed turns, null crossings, jets and false reflections |

The point calculation uses `raw.py`, `events.py`, `active.py` and `polynomial.py`. The interval calculation uses `signed_chart.py` and `vary.py`. The sign convention is metric signature (-,+,+,+) with the illustrated action T minus T squared over 2000. Residuals use the unrestricted density equations. The two calculations use different signed radial parameters and vary the density independently. The point checks use tolerances. The balls enclose values at specific events. The smooth extension and estimates on open sets use the proofs in the paper.

The files in `records/` include the complete standard outputs, Table I in decimal notation and a numeric index of the released PDF. Each row of `numerals.csv` links a number from the Poppler raw text stream to a source line, figure label or page number. It records joined scripts explicitly. Its purpose is to verify the transfer of numbers into print. Mathematical validity of the underlying identities requires separate arguments.

## Figures and formal results

For a byte comparison of the three illustrations, run `python3 -Bu replay.py --figures` or `python3 -B make_figures.py --check`. The figure program uses pdfLaTeX with Palatino and mathpazo. The reference build used TeX Live 2022 with the Palatino and mathpazo runtime packages at revisions 77161 and 77682. With a different TeX installation, run `python3 -B make_figures.py` in a separate copy to regenerate the illustrations. That command replaces the local illustration files and label records.

See [the Lean instructions](lean/README.md) for a new kernel run. The default experiment driver checks the archived transcript without a Lean installation. A fresh replay uses Lean 4.37.1 and the pinned mathlib revision. After Lake setup, `python3 -Bu replay.py --lean` also compiles and kernel-checks all 17 project modules. Table II in the paper describes the scope of the 161 named results.
