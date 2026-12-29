# Two-scale four-point amplitude

Use Python 3.11 or later with python-flint 0.9.0. In this directory run

~~~sh
python3 -B tail.py
python3 -B finite.py
~~~

Both programs require assertions. The first uses only integer and rational operations from the standard library. It checks the scalar estimates in the uniform comparison, including transcendental comparisons by positive Taylor bounds. The all-spin argument, crossing and high-energy estimates are analytic parts of the paper.

The second constructs every required Haar integral over the first 32 coincident poles using FLINT integers and rationals. It checks all signs and compares the results with levels.csv. To inspect a subset, pass level numbers, for instance “python3 -B finite.py 1 3 32”. The full calculation takes several minutes on one CPU.

Each data row lists the level, counts for the two diagonal tests and the mixed test, the weakest spin and test, and the floor of its ratio times 2^48. The diagonal A test includes the worst all-plus amplitude on the segment. There are 592 A, 1024 B and 528 mixed tests. The smallest ratio has floor 242584593192735 at level 3, spin zero. The initial interval calculation used 448-bit balls. The distributed calculation computes the same floors directly over the rationals. No external service or stored numerical library state is required.
