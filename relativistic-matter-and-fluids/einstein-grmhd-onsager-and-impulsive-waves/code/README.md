# Physical entropy in four-dimensional Einstein–GRMHD

Jannik Schilling

This companion contains the symbolic calculations, real and complex ball certificates, vector plot sources and the verification record for the monograph. The two sets of shocks have different equations of state. The six in Table II include rest mass. Table III uses radiation with zero or longitudinal magnetic flux.

## Recompute the certificates

Use Python 3.12 with SymPy 1.14.0 and python-flint 0.9.0. The native run needs a C++20 compiler with the address and undefined-behavior sanitizer runtimes, FLINT 3 development headers, GMP and MPFR. The recorded run used Python 3.12.3, Clang 18.1.3 and system FLINT 3.0.1. Set CXX for a different compiler executable and FLINT_PREFIX for a nonstandard installation prefix. No external project libraries, network access or precompiled executables are required once dependencies are installed. Run from the unpacked directory.

    shasum -a 256 -c SHA256SUMS
    python3 -B replay.py

The replay is serial. It uses a temporary directory for the two native executables. It fails on optimized Python, a failed identity, an unmet interval test, a sanitizer report, or a difference from the stored certificate bytes. Exact byte equality can be sensitive to arithmetic and formatting library versions. The expected terminal output is in verification.log.

* waves/algebra.py derives the symbol, entropy, jump and normal constraint identities. The count of 691 includes scalar entries of matrices. Additional polynomial divisions occur during the shock construction.
* waves/shocks.py reconstructs the six pairs at 400 bits. In waves/certificates.json, each record includes a signed root choice, two states, nine flux differences in each of two frames, an entropy weight, a quadrature and the difference. Bn and Bt are the field parameters in the interface frame of the paper. The four-vector components are stored separately. In the Euler record F and S are the two acoustic regions.
* coupling/coupled_onsager_raw.py and coupling/tensors.py verify 221 symbolic identities using four-dimensional metric contractions. The three headers in coupling/grproof supply the arithmetic, Bernstein and Taylor routines used by coupling/coupled_onsager_cert.cpp.
* coupling/certificates.txt contains 16 sequential records. Index i uses w = (80 + i mod 8)/112, lambda = (1 + i mod 8)/32 and L = floor(i/8)/4. Each bracket with suffix e−k denotes two outward integer endpoints scaled by ten to the negative k. The underlying residual tests precede rounding for display. Independent decimal and rational checks of printed enclosures run in replay.py.
* The entry D_geom = 0 denotes the theorem. The interval tests concern the conserved fluxes, timelike data, tidal coefficients and entropy integrals. They give no spacetime radius. The Fourier tests use scalar inputs and do not produce weak Einstein solutions.

## Rebuild the paper and compare printed numbers

The separate source archive includes the three vector PDFs and a prepared bibliography. The recorded build used pdfTeX 1.40.24 and BibTeX 0.99d in TeX Live 2022 with REVTeX 4.2, Palatino and mathpazo fonts, microtype and the packages listed in manuscript.tex. For a full rebuild run these commands inside the unpacked source directory.

    pdflatex -halt-on-error manuscript.tex
    bibtex manuscript
    pdflatex -halt-on-error manuscript.tex
    pdflatex -halt-on-error manuscript.tex
    pdflatex -halt-on-error manuscript.tex
    pdftotext -raw manuscript.pdf manuscript.raw

With the built source directory as the working directory and COMPANION set to the absolute path of this unpacked code directory, run

    python3 -B "$COMPANION/compare_numbers.py" . manuscript.raw

The reference extraction uses Poppler 26.12.0. Differences in extraction order, line breaks, glyph encoding or typesetting can change the result. The check uses each occurrence of a digit run with optional decimal part. It verifies the complete signed input and polynomial rows, region codes, rounded shock weights, both magnetic choices, crossing fractions, tidal signs, residual powers and check counts against the records. It compares all remaining tokens by section with multiplicities against TeX literals, counter sequences, generated references and plot labels. It checks bibliography numbers in entry order and page headers separately. The output is in numbers.log. Indices and document counters are transcription checks. The analytic proofs are outside the scope of the scripts.

The three files under figures are self-contained TikZ sources. Run pdflatex on each in a fresh directory to regenerate the corresponding figure PDF. The comparison script also evaluates the plotted coordinates against the characteristic polynomial, shock data and rational profile to their rounding precision in TeX points. Blue and red encode different physical quantities in each panel as specified by the captions.

## Reference files

The SHA256SUMS in this directory covers all other files of this companion. The following SHA-256 digests identify the matching manuscript and source archive.

    54afc68aac1dd2a0d9f1d52bdded4d7047a48cd2197de181c7f90fa57a1298bb  manuscript.pdf
    3d812b271b80dcc4b78f89f0473a1c1526f603cde98d1323b40fb57486e6876e  arxiv-submission.tar.gz
