# Escape and coexistence in outer length billiards

**Daniel Duncan** · Independent Researcher · ORCID [0009-0007-4983-5980](https://orcid.org/0009-0007-4983-5980) · [Research website](https://danielduncanresearch.com/)

[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25363344.svg)](https://doi.org/10.5281/zenodo.25363344) · [CC BY 4.0](LICENSE)

**Keywords** · Outer length billiards, Invariant curves, Piecewise rotations, Dynamical systems, Recurrence, Polygonal billiards, Escaping orbits, KAM Theory, Ergodicity, Piecewise linear hyperbolic maps, Sawtooth map

[Paper (PDF)](outer-escape-threshold.pdf) · [LaTeX source](outer-escape-threshold.tex) · [Verification files](anc/README.md)

## Abstract

How thin must a rectangle be before escape in the outer length billiard has area zero? The critical ratio of the shorter side to the longer is q<sub>∗</sub> = 0.34856745835938… Below it the escaping set has area zero. Above it both escaping and bounded orbits fill open sets of infinite area. As the ratio decreases to q<sub>∗</sub>, the lower limiting fractions on a section at infinity exceed 14% and 56%, respectively. Two of the simplest islands have areas tending to zero. I count the longer orbits by reduced fractions. On the thin side I keep track of cuts that disappear on passing from a cylinder to a torus. The same argument gives null escape for two ranges of isosceles triangles with commensurable step counts.

## Main results

**Theorem 1.** Let q be the ratio of the shorter side of a rectangle to the longer. For 0 &lt; q &lt; q<sub>∗</sub> = 0.34856745835938… the escaping set has planar area zero. For q<sub>∗</sub> &lt; q ≤ 1 the escaping and bounded sets each contain an open set of infinite planar area. The case q = q<sub>∗</sub> remains open.

Write E(q) and A(q) for the lower fractions of escaping and bounded points on the corner section. As q decreases to q<sub>∗</sub> from above, their lower limits are at least ℒ/6 and 2ℒ/3, respectively, where ℒ = 3 log 2 − π²/8. At the square, E(1) &gt; 0.01575657804994 and A(1) &gt; 0.8364893.

**Theorem 2.** Take the triangle with vertices (−1, 0), (1, 0), (0, h), where h &gt; 0, and put L = √(1 + h²). Suppose L artanh(1/L) / log(1 + L) is rational. The escaping set has planar area zero for h<sub>c</sub> &lt; h &lt; h<sub>1</sub> and for h &gt; h<sub>2</sub>, where h<sub>c</sub> = 0.01171490436503…, h<sub>1</sub> = 0.45217674691976… and h<sub>2</sub> = e√(e² − 2).

**Theorem 3.** For a piecewise affine return on the cylinder with a common hyperbolic linear part, mark even the cuts that disappear on the torus. Under the area, invertibility, periodicity, zero mean gain and direction hypotheses of Section 8.1, every positive power of the torus map is ergodic. The lift to the cylinder is conservative and ergodic. Almost every lifted orbit is unbounded in both directions in level and returns infinitely often to every open band.

## Reproducing the verification

The checks ran with Python 3.14.2 and assertions enabled. Start at the repository root.

~~~sh
python -m pip install python-flint==0.9.0 sympy==1.14.0 mpmath==1.3.0 numpy==2.5.5
cd anc
python -B verify.py
~~~

A successful run ends with `Checks completed.` The program checks the two harmonic sums at the first 1,024 cutoffs. It tests the trace and endpoint bounds on 6,515 intervals and the flat triangle inequalities on 1,000 intervals. The last 23 hexagon examples are numerical experiments.

## Building the paper

Run pdfLaTeX twice from the repository root. The release build used TeX Live 2025.

~~~sh
pdflatex -no-shell-escape -halt-on-error outer-escape-threshold.tex
pdflatex -no-shell-escape -halt-on-error outer-escape-threshold.tex
~~~

## Repository contents

| File | Contents |
| --- | --- |
| [outer-escape-threshold.pdf](outer-escape-threshold.pdf) · [outer-escape-threshold.tex](outer-escape-threshold.tex) | Deposited manuscript and complete LaTeX source |
| [anc/README.md](anc/README.md) | Verification instructions and dependencies |
| [verify.py](anc/verify.py) | Runs the checks in the paper |
| [charts.py](anc/charts.py) | Coordinate changes, kick vectors and periods |
| [series_audit.py](anc/series_audit.py) | Changes of support and the cubic term for the equilateral triangle |
| [bounds.py](anc/bounds.py) | Trace, endpoint and square twist bounds |
| [rectangles.py](anc/rectangles.py) | Short words, phase inequalities, parameter covers and areas |
| [height_bounds.py](anc/height_bounds.py) | Sign changes at the limiting heights for the triangles |
| [hyperbolic.py](anc/hyperbolic.py) | Direction tests for rectangles and triangles |
| [twist.py](anc/twist.py) | Numerical twist calculations for cyclic hexagons |

## Citation

Cite the [Zenodo version of the manuscript](https://doi.org/10.5281/zenodo.25363344).

~~~bibtex
@misc{duncan2026outerescapethreshold,
  author       = {Duncan, Daniel},
  title        = {{Escape and coexistence in outer length billiards}},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25363344},
  url          = {https://doi.org/10.5281/zenodo.25363344},
  keywords     = {Outer length billiards, Invariant curves, Piecewise rotations, Dynamical systems, Recurrence, Polygonal billiards, Escaping orbits, KAM Theory, Ergodicity, Piecewise linear hyperbolic maps, Sawtooth map},
  copyright    = {Creative Commons Attribution 4.0 International}
}
~~~

## Related work by the author

- [Escaping orbits in polygonal outer length billiards](https://github.com/Vexpatrix/outer-polygonal-escape)
- [Periodic disks in the elliptic sawtooth map](https://github.com/Vexpatrix/outer-sawtooth-disks)
