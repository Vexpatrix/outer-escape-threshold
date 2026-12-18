"""Exact branch formulas and directed parameter covers for rectangles."""

from fractions import Fraction

import sympy as sp

from flint import arb, ctx
import mpmath as mp


def kappa(q):
    c = (1+q*q).sqrt() if isinstance(q, arb) else mp.sqrt(1+q*q)
    arg = (c+1)*(c+q)/q
    return (arg.log() if isinstance(q, arb) else mp.log(arg))/(2*c)


def pairs(q):
    k = kappa(q)
    return [(1, 2*q*k, Fraction(0)), (1, 2*k, Fraction(0))]


def branch(pairs, word, gain):
    M = sp.eye(2)
    b = sp.zeros(2, 1)
    maps = []
    for j, label in enumerate(word):
        k, s, e = pairs[j % len(pairs)]
        A = sp.Matrix([[1, -k], [s, 1-s*k]])
        shift = sp.Matrix([e-label, s*(e-label-sp.Rational(1, 2))])
        maps.append((A, shift))
        M = A*M
        b = A*b+shift
    centered = (sp.eye(2)-M).inv()*(b-sp.Matrix([0,gain]))
    centered = centered.applyfunc(sp.cancel)
    phase_values = []
    u = centered
    for A, b in maps:
        u = (A*u+b).applyfunc(sp.cancel)
        phase_values.append(u[0])
    assert (u-centered).applyfunc(sp.cancel) == sp.Matrix([0,gain])
    return centered, phase_values


def cover(word, gain, left, right):
    h, v = sp.symbols('h v')
    _, phases = branch([(1, h, 0), (1, v, 0)], word, gain)
    def factored(f):
        numerator, denominator = sp.fraction(sp.cancel(f))
        return sp.factor(numerator)/sp.factor(denominator)

    calculate = sp.lambdify((h, v), [factored(f) for f in phases], modules=[{}], cse=True)
    queue = [(Fraction(left), Fraction(right))]
    accepted = 0
    worst = 1.
    while queue:
        l, r = queue.pop()
        mid, rad = (l+r)/2, (r-l)/2
        assert rad > Fraction(1, 10**13), (l, r, word)
        q = arb(mid.numerator)/mid.denominator + arb(0, arb(rad.numerator)/rad.denominator)
        k = kappa(q)
        intervals = calculate(2*q*k, 2*k)
        if all(f > 0 and f < 1 for f in intervals):
            accepted += 1
            worst = min(worst, *(float(f.lower()) for f in intervals), *(float((1-f).lower()) for f in intervals))
        else:
            queue.extend([(l, mid), (mid, r)])
    return accepted, worst, phases


def ellipse_fraction(m, cut_data):
    a, b = m[0,0], m[0,1]
    c, d = m[1,0], m[1,1]
    G = mp.matrix([[c, (d-a)/2], [(d-a)/2, -b]])
    if G[0,0] < 0:
        G = -G
    inverse = G**-1
    r2 = min(margin**2/(normal.T*inverse*normal)[0] for normal, margin in cut_data)
    return mp.pi*r2/mp.sqrt(mp.det(G))


def island(word, strength, gain):
    n = len(word)
    d = sp.Symbol('D')
    center, _ = branch([(1,d,0)], word, gain)
    u, r = mp.matrix([mp.mpf(str(x.subs(d, str(strength)).evalf(mp.mp.dps))) for x in center])
    m = mp.eye(2)
    A = mp.matrix([[1, -1], [strength, 1-strength]])
    cuts = []
    for k in word:
        m = A*m
        u = u-r-k
        r += strength*(u-mp.mpf('.5'))
        assert 0 < u < 1
        cuts.append((m[0,:].T, min(u, 1-u)))
    return mp.nstr(ellipse_fraction(m, cuts)*n, 19)


def certify_square_area(word, gain):
    D = arb(2).sqrt()*(arb(1)+arb(2).sqrt()).log()
    d = sp.Symbol('D')
    _, expressions = branch([(1,d,0)], word, gain)
    # Evaluate even constant fractions as balls. Lambdify returns a Python
    # float for a constant 1/2. Horner evaluation also avoids float quotients
    # of any integer coefficients introduced in future words.
    def polynomial(expr):
        value = arb(0)
        for c in sp.Poly(expr,d,domain=sp.ZZ).all_coeffs():
            value = value*D+int(c)
        return value

    phases = []
    for expr in expressions:
        num, den = sp.fraction(sp.cancel(expr))
        divisor = polynomial(den)
        assert not divisor.contains(0)
        phases.append(polynomial(num)/divisor)
    matrix = [[arb(1),arb(0)],[arb(0),arb(1)]]
    normals = []
    for phase in phases:
        assert phase > 0 and phase < 1
        a,b = matrix
        v = [a[j]-b[j] for j in (0,1)]
        matrix = [v,[b[j]+D*v[j] for j in (0,1)]]
        normals.append(v)
    a,b = matrix[0]
    c,e = matrix[1]
    assert -2 < a+e < 2 and not (a+e).contains(-1) and not (a+e).contains(0)
    sign = 1 if c > 0 else -1
    p,q,r = sign*c, sign*(e-a)/2,-sign*b
    det = p*r-q*q
    assert p > 0 and det > 0
    lower = []
    upper = []
    for phase, (u,v) in zip(phases,normals):
        margin = phase.min(1-phase)
        area = len(word)*arb.pi()*det.sqrt()*margin**2/(r*u*u-2*q*u*v+p*v*v)
        lower.append(area.lower())
        upper.append(area.upper())
    # The minimum over the constraints is the exact maximal centered ellipse.
    return min(lower).union(min(upper))


def threshold_area_check():
    h,v = sp.symbols('h v')
    H = sp.Matrix([[1,-1],[h,1-h]])
    B = sp.Matrix([[1,-1],[v,1-v]])*H
    a,b,c,d = B
    G = sp.Matrix([[c,(d-a)/2],[(d-a)/2,-b]])
    L = sp.Matrix([[1,-1]])
    assert sp.cancel((L*G.adjugate()*L.T)[0]-(2-v)) == 0
    assert sp.cancel((L*H*G.adjugate()*H.T*L.T)[0]-(2-h)) == 0
    assert sp.cancel(G.det()-(4-sp.trace(B)**2)/4) == 0
    stack = [(Fraction('.3485674583'),Fraction('.410425'))]
    def comparison(q):
        k = kappa(q)
        u = 2-2*q*k
        z = 2-2*k
        V = 4-u*z
        margin_h = arb('0.5')-2/(u*V)
        margin_v = arb('0.5')-1/V
        return u*margin_h**2-z*margin_v**2, margin_h

    assert comparison(arb('.41043'))[0] < 0
    assert comparison(arb('.410426'))[0] < 0
    count = 0
    while stack:
        l,r = stack.pop()
        m,w = (l+r)/2,(r-l)/2
        q = arb(m.numerator)/m.denominator+arb(0,arb(w.numerator)/w.denominator)
        difference, margin_h = comparison(q)
        if difference > 0 and margin_h > 0:
            count += 1
        else:
            assert w > Fraction(1, 10**12)
            stack.extend(((l,m),(m,r)))
    print(f'Threshold E2 phase limiter verified through q=.410425 in {count} directed cells.')
    print('Directed counterexample: the opposite phase limits E2 at q=.410426.')


def cross_checks():
    # Start from the signed floor lists and calculate the two sets of phases.
    ds,dl=sp.symbols('ds dl')
    u,z=2-ds,2-dl
    V=4-u*z
    steps=[(1,ds,0),(1,dl,0)]
    _,saddle=branch(steps,(0,-1),1)
    _,island_phases=branch(steps,(0,-1,-1,-1),1)
    half=sp.Rational(1,2)
    assert all(sp.cancel(actual-half-want)==0 for actual,want in zip(
        saddle+island_phases, [z/V,2/V,2/(u*V)-1/u,1/V,2/(u*V),1/V]))
    def matrix(D):
        return sp.Matrix([[1,-1],[D,1-D]])
    B=matrix(dl)*matrix(ds)
    G=sp.Matrix([[B[1,0],(B[1,1]-B[0,0])/2],[(B[1,1]-B[0,0])/2,-B[0,1]]])
    assert all(sp.expand(v)==0 for v in B.T*G*B-G)
    assert sp.expand(4*G.det()-u*z*V)==0
    g=sp.Matrix([[1,-1]])
    for row,val in [(g,z),(g*matrix(ds),u)]:
        assert sp.expand((row*G.adjugate()*row.T)[0]-val)==0
    print("Two rectangle gain-one words and both phase constraints agree symbolically.")


def run():
    cross_checks()
    mp.mp.dps = 50
    ctx.prec = 200
    q_star = mp.findroot(lambda q:kappa(q)-1, (.3, .4))
    print('q* =', mp.nstr(q_star, 23))
    for period, gain, lo, hi in [(2,1,'.3485674583','.5394'),
                                 (4,1,'.3485674583','.9118'),
                                 (3,2,'.8975','1')]:
        word = {2:(0,)+(-1,)*3,4:(0,)+(-1,)*7,3:(-1,)*3+(-2,)*3}[period]
        count, margin, phase = cover(word, gain, lo, hi)
        print(f'period {period}, gain {gain}: word {word}, {count} directed cells, minimum lower endpoint (rounded) {margin:.5g}')
        if period == 2:
            print('Threshold orbit phases:', [sp.factor(p-sp.Rational(1,2)) for p in phase])

    square = mp.sqrt(2)*mp.asinh(1)
    print('Square central island:', island((0,), square, 0))
    for period, gain in ((2, 0), (3, 1)):
        word = (-1,0) if period==2 else (0,0,0)
        print(f'Square P={period}, gain={gain}: word {word}, fraction {island(word, square, gain)}')
    central = certify_square_area((0,), 0)
    bounded = certify_square_area((-1,0), 0)+central
    escapes = certify_square_area((0,0,0), 1)
    assert bounded > arb('.8364893') and escapes > arb('.01575657804994')
    print(f'Directed square fractions: bounded {bounded.str(20)}, forward {escapes.str(20)}')
    threshold_area_check()

    # A monotone rectangular box bound for the trace gives a simpler certificate
    # than taking a derivative of its product of correlated factors.
    minimum = 1.
    for i in range(6515):
        a = arb('0.3485') + arb(i)*arb('0.0001')
        q = a+arb('0.00005', '0.00005')
        k = kappa(q)
        b = (2-2*k)*(2-2*q*k)-2
        minimum = min(minimum, float((-1-b).lower()))
        assert b < arb('-1.4307')
    print(f'Rectangle trace <-1.4307 on [.3485,1], certified gap from -1 > {minimum:.5g}.')


if __name__ == '__main__':
    run()
