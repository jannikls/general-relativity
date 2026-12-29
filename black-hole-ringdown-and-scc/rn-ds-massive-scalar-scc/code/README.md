# Massive scalar transmission and the half-index boundary

The archive contains all project-specific sources, arithmetic headers, schedules and records. No sibling checkout, compiler or network is needed for routine verification after installing the Python dependencies. Use a fresh extraction with CPython 3.12. Keep virtual environments and output logs outside it because the inventory includes every file except its manifest.

    python3 -m pip install -r requirements.txt
    python3 -B verify_all.py --symbolic
    shasum -a 256 -c SHA256SUMS

The verifier recomputes 74 symbolic identities with --symbolic. Its standard checks include the independent angular and sector algebra, 70 one-thread scalar Arb margins, 27 rational inequalities, all seams in both directions, transverse slopes, transmission, seven precise crossing enclosures, every grid refinement, and independent phase-corrected fits. The primary numerical records and problem-specific C++ inputs have a second set of digests in records.sha256, transcribed from the original seals. The C++ programs, input schedules and shared headers are unchanged. The Python drivers use local imports and reject optimization. The verifier runs both negative interpreter tests on every Python file. For individual tests both commands below must exit with status one and the explicit refusal.

    python3 -B -O verify_all.py
    python3 -B -OO verify_all.py

## Reading the evidence

The replay log binds the actual translation units and headers to each ordered output slice, including its arguments, length and two digests. Both streams are matched to the respective archived bytes. The separately recorded mutation tests pair a valid baseline with a mass on the wrong side, an insufficient strip height, an invalid circle bound or a displaced Newton center. A displaced seam is also rejected locally. The logs document executed calculations. Offline checking does not rerun the large interval sweeps or formally verify the PDE arguments.

- inputs.py builds every translation unit in memory, including the spin substitution, high precision extension and higher grid limits. Its ordered job lists fix the output concatenation.
- angular.cpp, barrier.cpp and monopole.cpp cover the infinite form, the deformed current and the bounded frequency rectangle. Counts in the last two records are successful recursive leaves, eight starting intervals per line.
- massive_scc_r2_cert.cpp supplies continuation and transmission. The columns in curves.txt and rotated.txt are family, geometry index and count, index-panel number and count, centers in the scaled mass and separation constant, enclosed solutions in the same order, slope and transmission. Last panels append crossing mass, mass divided by the square root of the inner surface gravity, and crossing transmission. Each integer pair shares a power of ten. Family zero varies spin. Families one and two vary separation at zero spin and three eighths. seams.py uses integers and exact fractions.
- precision.txt contains the row index followed by mass, transmission, scaled mass, squared field mass, the two scaled unknowns and two null orbit ratios. The first two values have unit width in the forty-fourth decimal place. points.txt gives independent coarser evaluations for the two reference geometries.
- interior.cpp emits terminal rows and selected primary traces in evolution.csv. refined.csv adds terminal rows. The primary rates.csv is regenerated in memory. Cases zero through eleven are driven event models, twelve and thirteen controls, and the rest prescribed interior data. Terminal columns after the tag are case, two grid sizes, inner gravity, radius, log lapse, mass, two energy monitors, two constraint monitors, raw fitted rate, control drift, minimum mass increment, starting radius, minimum terminal-ray radius, maximum absolute lapse derivative, scalar mass, cosmological constant and imposed rate. Ray columns are case, advanced time, radius, log lapse, scalar derivative, mass, lapse derivative and the two radius derivatives in advanced and retarded order.
- massive_scc_r2_raw.py and the local grproof helper contract the metrics. angular_identity.py, sector_identities.py and angular256.py use separate derivations. bootstrap.py checks bounds for the prescribed-data estimate.

## Optional paid replay

Only the two commands below submit work. Install modal==1.5.3 separately and configure the personal profile for workspace jannik-21093. The drivers reject other profiles, workspaces and token overrides. The replay creates a clean Ubuntu 24.04 x86-64 environment, installing g++, libflint-dev, libmpfr-dev and libgmp-dev. It uses up to 32 containers of eight vCPUs. The four negative experiments use at most four such containers. The remote payload contains source and header bytes. The comparison with archived results takes place on the client. There is no local C++ fallback.

    MODAL_PROFILE=personal python3 -B replay.py > ../new-replay.log
    MODAL_PROFILE=personal python3 -B mutations.py > ../new-controls.log

The archived run used GCC 13.3.0 and FLINT 3.0.1. Both C++20 builds disable contraction. The second additionally checks address and undefined behavior with signed overflow traps. Worker IDs and timing fields change across runs. Exact output comparison assumes compatible toolchain and numeric libraries. Grid results are empirical floating-point diagnostics. No full comparison across CPU architectures is claimed.
