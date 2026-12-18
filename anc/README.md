# Escape and coexistence in outer length billiards

Run `python -B verify.py` from the directory containing this file. Leave assertions enabled. Tested with Python 3.14.2, python-flint 0.9.0 and SymPy 1.14.0, mpmath 1.3.0 and NumPy 2.5.5. No network access is required.

The series check expands the exact squared length, forms the area determinant and integrates the phase coefficients before composing the two changes. The program also checks the equilateral single-change coefficient and both numerator-one harmonic sums for the first 1,024 cutoffs. The trace brackets, 6,515 derivative and endpoint boxes, identities, three phase covers and square areas are proof checks. The printed floor strings are fixed inputs. SymPy solves them exactly before Arb encloses the phases. The hyperbolic tests check the gain-one saddle and both ellipse constraints from the floor lists, three cut directions, the projective ratios, the height brackets and 1,000 flat-triangle boxes. Decimal root searches are illustrative. The last 23 hexagon rows are numerical experiments.

Open inequalities pass only when the enclosing balls separate. Reported margins and estimated roots in the console are rounded for display. The program exits with an error on a failed check.
