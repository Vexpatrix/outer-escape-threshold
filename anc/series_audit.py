"""Exact expansion from one hyperbolic-function formula and the area equation."""

import sympy as S


def zero(expr):
    assert S.expand(expr) == 0, S.factor(expr)


def one_crossing(s, c2, d, p):
    """s is the crossed side length, d is the change in squared half-spacing."""
    v = 4*p-2
    # j equals the horizontal component of the old focal displacement.
    j = (4*d-s**2)/(2*s)
    # h=1/a. Expand the exact squared length, then take the positive root.
    h = S.Symbol('h')
    c = S.sqrt(c2)
    t = S.atanh(c*h)
    ratio = 1+d*h**2+(1-c2*h**2)*s/(2*c)*(
        S.sinh(v*t)+j/(2*c)*(1-S.cosh(v*t)))
    squared = S.series(ratio, h, 0, 4).removeO()
    radial = S.series(S.sqrt(squared), h, 0, 4).removeO().expand()/h
    f0, f1, f2 = (S.factor(radial.expand().coeff(h,i)) for i in range(3))
    anew = 1/h+f0+f1*h+f2*h**2

    # Treat the coefficients of the phase and their p derivatives as
    # separate unknowns. The area identity is triangular in the latter.
    g, gp = S.symbols('g0:4'), S.symbols('u0:4')
    phase = sum(g[i]*h**i for i in range(4))
    jac = S.Matrix([[-h**2*anew.diff(h), anew.diff(p)],
                    [-h**2*phase.diff(h), sum(gp[i]*h**i for i in range(4))]])
    def density(z, x):
        return S.series(S.atanh(z*x)/(z*x), x, 0, 4).removeO()
    new_h = S.series(1/anew, h, 0, 4).removeO()
    new_density = S.series(density(S.sqrt(c2+d),h).subs(h,new_h),h,0,4).removeO()
    balance = S.Poly(jac.det()*new_density-density(c,h), h)
    known = {}
    for i in range(4):
        eq = balance.nth(i).subs(known)
        assert eq.diff(gp[i]) == 1
        known[gp[i]] = -eq.subs(gp[i],0)
        known[g[i]] = S.factor(S.integrate(known[gp[i]], (p,0,p)))
        zero(balance.nth(i).subs(known))
    assert known[g[0]] == p and known[g[1]] == 0
    return f0, f1, f2, known[g[2]], known[g[3]]


def compose(step, s1, s2, c2, d1, d2, first_phase, p):
    f0, f1, f2, g2, g3 = step(s1, c2, d1, p)
    k0, k1, k2, q2, q3 = step(s2, c2+d1, d2, p)
    f0, f1, f2, g2, g3 = [f.subs(p, first_phase) for f in (f0, f1, f2, g2, g3)]
    k0, k1, k2, q2, q3 = [k.subs(p, first_phase+S.Rational(1, 2)) for k in (k0, k1, k2, q2, q3)]
    return (f0+k0, f1+k1, f2+k2-f0*k1+s2*g2, g2+q2, g3+q3-2*f0*q2)


def run():
    s, c2, d, p = S.symbols('s c2 d p', positive=True)
    independent = one_crossing(s, c2, d, p)
    given = (s*(p-S.Rational(1, 2)), 2*d*p*(1-p),
             s*(c2+d+c2/3)*p*(p-1)*(2*p-1),
             2*d*p*(1-p)*(p-S.Rational(1, 2))/3,
             s*(c2+d)*p*(p-1)*(2*p-1)**2/3)
    for a, b in zip(independent, given):
        zero(a-b)
    print('Single transition: F0--F2 and G2--G3 are exact identities.')

    # The equilateral triangle uses one replacement in two-step units.
    eq = {s:S.sqrt(3), c2:S.Rational(3,4), d:0}
    zero(independent[1].subs(eq))
    zero(independent[3].subs(eq))
    zero(S.expand(independent[2].subs(eq)).coeff(p, 3)-2*S.sqrt(3))
    print("Equilateral single-change cubic coefficient: 2 sqrt(3).")

    calc = compose(one_crossing, s, s, c2, (2*d-s**2)/4, (2*d+s**2)/4, p/2, p)
    # The centrally symmetric chart counts T-steps rather than T^2-steps.
    calc = (*calc[:3], 2*calc[3], 2*calc[4])
    stated = (s*(p-S.Rational(1, 2)), -s**2*(p-S.Rational(1, 2))/4+d*(-p**2+p+S.Rational(1, 2))/2,
              s*(s**2*(1-p)**2/16+c2*p*(p-1)*(2*p-1)/3+d*(p-1)*(4*p**2+p-1)/8),
              s**2*p*(1-p)/8+d*p*(1-p)*(p-S.Rational(1, 2))/6,
              s*(s**2*p*(p-1)**2/8+c2*p*(p-1)*(p**2-p+1)/3+d*(p**4/3-5*p**3/12+p**2/6-p/12)))
    differences = [S.factor(a-b) for a, b in zip(calc, stated)]
    for name, difference in zip(('F0','F1','F2','G2','G3'), differences):
        print(f'Symmetric corner {name}: {difference}')
    assert all(v == 0 for v in differences)


if __name__ == '__main__':
    run()
