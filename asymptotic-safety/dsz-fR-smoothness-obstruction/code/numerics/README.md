# Numerical experiments

These are floating-point diagnostics. The interval calculations at the parent level are separate. Use Python 3.12, mpmath 1.3, NumPy and SciPy. The table of integrator outcomes was obtained with SciPy 1.15.3. Use a working copy of this directory for reruns, keeping the extracted inventory unchanged. All examples write results to standard output. Stop locations, timings and continuations after singular events can change with the numerical environment.

## Shooting

~~~sh
python3 -B experiments.py scan
python3 -B experiments.py integrators
python3 -B traces.py
python3 -B e2line.py shot
python3 -B e2line.py scan -.0364 .0262 .0338 39
python3 -B e2line.py scan -.0600 .036 .056 41
python3 -B rect.py grid
python3 -B xing.py newton 60
python3 -B xing.py six 50
~~~

The scan file contains Brent roots of the frozen residue at thirteen slopes. Four small brackets in the first slope are separately validated with Arb. The e2line records use coarser multiprecision grids with linear interpolation and a stop near vanishing traces. The grid calculation uses 40 decimal digits. The traces file gives illustration samples, with an analytic match from local expansions and one DOP853 emulation. The integrator records contain both terminating and nonterminating outcomes. A success code past an event does not validate continuation through that event.

The file figure3.csv gives approximate readings of the black line of Fig. 3 in [DSZ](https://arxiv.org/pdf/1504.07656#page=23). The arXiv digest is the first entry in records/pdfs.txt. Convert PDF page 23 to SVG with pdftocairo. In the first long black path of stroke width 11.9056, read the M and L coordinates before the path transform. Calibrate x = 2201.835938 and 3481.40625 to heights 0.030 and 0.050, and y = 6248.554688 and 7193.632812 to slopes −0.070 and −0.040. Interpolate linearly at the recorded slopes. The line thickness limits accuracy. The readings are plotted as a visual reference only.

## Beyond the last fixed point

~~~sh
python3 -B beyond6.py germ 50 300
python3 -B beyond6.py family 60 2 9
python3 -B fold.py
python3 -B beyond6.py bisect 90 17 227.397916 26.836219 1.1 1.3 50 50
python3 -B sepfollow.py 45 17 227.397916 26.836219 1.1 1.3 50 36
python3 -B sepfollow.py 45 17 227.625313916 26.836219 1.1 1.3 50 36
~~~

The fold program follows the upper root of the frozen quadratic. This is a reduced model. The two restart records use the full equation beyond an approximate state at 17. Their last segments depart substantially in q. The short bisect17 record preserves the convergence diagnostics through the fiftieth halving. These calculations are supplementary to the direct boundary-value calculation below and do not give an existence or uniqueness certificate.

~~~sh
python3 -B boundary.py 1 1.568
python3 -B boundary.py 2 1.568
python3 -B boundary.py 4 1.568
python3 -B boundary.py 2 1.570
~~~

These commands generate coarse.csv, fine.csv, profile.csv and alternate.csv respectively. The file fold.txt is the numerical Newton seed. The code uses 42-digit Decimal arithmetic for the nonlinear solve, interpolates the initial guess in double precision and prints 16 significant digits. It enforces the full differential equation at five of the six nodes per cell, fixes h and p at 6 and q at 54, and reports nodes through 50. The text files for the refined grids contain the maximum unscaled differential residual at collocation nodes before each Newton update. Such residuals only check the discrete system. The boundary condition, resolution tests, terminal buffer and absence of detected poles do not prove shadowing, analyticity at six or continuation to infinity.
