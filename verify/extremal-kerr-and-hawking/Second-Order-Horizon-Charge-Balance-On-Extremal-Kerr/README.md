# Compensated second-order horizon-charge balance on extremal Kerr

Jannik Schilling

This archive accompanies the paper of the same title. Extract it into an empty directory and run the following command at the top level using Python 3.12. It uses only the standard library and runs without a network connection.

~~~sh
python3 -B -I verify.py
~~~

The program checks the exact file list and SHA-256 digests, then runs the two numerical consistency checks. Keep newly generated outputs outside this directory. The digests detect changes relative to the included manifest. They do not authenticate the distribution.

## Reading the results

* [Angular rates and spectra](angular/README.md) describes the trial energies, ball certificates, symbolic transcript and a separate numerical quadrature. In [the catalog](angular/data/catalog.csv), the physical comparison specified in the paper uses the **completed** columns. Each ordered coefficient is the sum of the frame-dependent source term and the transverse correction. The two sets of 105 entries use different shear profiles. The spectra also require the reflection specified in the paper.
* [Pulse data and evolution](dynamics/README.md) describes the coupled first-order equation and the projection it drives. [The primary fine history](dynamics/data/wide-300-12-36-200.csv) stores the integral H and the two endpoint contributions C and G. Subtract the initial endpoint values before forming increments. The earlier bulk comparison failed the relative threshold. The extended-precision histories are a separate calculation.
* Run the optional command below from this directory with pdfLaTeX, TikZ, T1 Palatino and mathpazo installed to regenerate the two paper figures in a neighboring directory. Use an empty output location.

~~~sh
python3 -B figures.py ../figures
~~~

The two guides give the full reproduction commands and compiler dependencies. The symbolic checks cover specific identities. The interval calculations use the analytic truncation estimates in the paper. Neither the offline checks nor agreement of the pulse histories establishes a continuum error bound or verifies the analytic existence and asymptotic arguments. The second-order numerical observable is a horizon projection. The experiment does not evolve a full second-order metric.
