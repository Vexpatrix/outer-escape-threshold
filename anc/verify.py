"""Run the checks in this directory with Python assertions enabled."""
if not __debug__:
    raise RuntimeError("Please use Python without -O")
import charts, bounds, series_audit, rectangles, twist, height_bounds, hyperbolic

def check_harmonics():
    from fractions import Fraction
    H = [Fraction(0)]
    grid = [Fraction(0), Fraction(0)]
    for m in range(1, 1025):
        H.append(H[-1]+Fraction(1, m))
        if m >= 2:
            grid[m % 2] += 1/Fraction(m, 2)
        assert grid == [H[m//2], 2*(H[m]-H[m//2]/2-1)]
    print("Even and odd singular sums checked at 1024 cutoffs.")


check_harmonics()
charts.check()
bounds.check()
series_audit.run()
rectangles.run()
height_bounds.check()
hyperbolic.symbolic()
hyperbolic.flat_threshold_certificates()
print('Numerical hexagon sample')
twist.run()
print("Checks completed.")
