"""Algebraic hyperbolicity and singular-direction tests."""

import sympy as s
from flint import arb, ctx
from mpmath import mp


def sector(k, ell):
    return s.Matrix([[1, -k], [ell, 1-ell*k]])


def wedge(a, b):
    return s.det(s.Matrix.hstack(a,b))


def zero(v):
    assert s.cancel(v) == 0, s.factor(v)


def symbolic():
    h, v, m = s.symbols('h v m')
    first = sector(1,h)
    B = sector(1,v)*first
    d, e = s.Matrix([1,1]), first.inv()*s.Matrix([1,1])
    zero(wedge(B*d,d)-(v-2))
    zero(wedge(B*e,e)-(h-2))
    D, H = wedge(d,e), wedge(B*d,e)
    # rho = (H-mu*D)/(H-D/mu)
    remainder = s.rem(s.expand(m*(m*(H-m*D)-(H-D/m))), m**2-s.trace(B)*m+1,m)
    zero(remainder)
    print('Rectangle determinants and rho*mu=1 verified over Q(h,v).')

    a, k, ell = s.symbols('a k ell')
    L = ell*k
    A = (2-k)*(2-ell*a)-a
    # At the tall end put t=1/L_side. Then ell=1/(2t), a=atanh(t).
    t = s.symbols('t', positive=True)
    tall_A = A.subs({ell:1/(2*t), a:s.atanh(t), k:t*s.log(1+1/t)})
    assert s.limit(tall_A,t,0,dir='+') == 3
    U = a*(1-L)+2*k
    W = 2*ell+1-L
    N = 1-2*L-k*(1-L)
    M = a*(1-L)*(-N)-k*(3-4*L-2*k*(1-L))
    P, Q = sector(a,ell), sector(k,1)
    B = sector(k,ell)*Q*P
    trace = s.trace(B)
    tau = -trace
    delta2 = trace**2-4
    zero(trace+2-(1-L)*A)
    zero(trace-2+U*W)
    D0 = s.Matrix([a,1])
    D1 = P.inv()*s.Matrix([k,1])
    D2 = (Q*P).inv()*s.Matrix([k,1])
    for i, d in enumerate((D0,D1,D2)):
        zero(wedge(B*d,d)-((L-1)*U if i==1 else -(a*N+k*(2-k))))

    def projective(i, j):
        D = wedge(i,j)
        return s.cancel(D/(2*wedge(B*i,j)+tau*D))

    flat = projective(D0,D1)
    tall = s.cancel(-1/(delta2*flat))
    zero(flat-projective(D1,D2))
    zero(flat-k/((2-k)*(1-L)*U))
    zero(tall-(2-k)/(k*W*A))
    zero(tall-1/(tau+2)-2*a/(k*W*U*A))
    zero(1/tau-tall-2*(A+k-2)/(k*W*A*tau))
    zero(flat-1/(tau+2)+2*N/((2-k)*(1-L)*W*U))
    zero(1/tau-flat+2*M/((2-k)*(1-L)*U*tau))
    print('Isosceles trace, determinants and all projective-ratio identities verified.')


def flat_threshold_certificates():
    ctx.prec = 120
    nmax = arb('-10')
    kcmin = arb('10')
    derivmax = arb(0)
    for j in range(1000):
        x = arb(1)+(arb(j)+arb('0.5', '0.5'))/10000
        k = (1+x).log()/x
        kp = (1/(1+x)-k)/x
        lam = (1+x).log()/2
        lp = 1/(2*(1+x))
        N = 1-2*lam-k*(1-lam)
        Np = -(2-k)*lp-kp*(1-lam)
        Y = 3-4*lam-2*k*(1-lam)
        Yp = -2*(2-k)*lp-2*kp*(1-lam)
        kc = k*Y/((1-lam)*(-N))
        kcp = kc*(kp/k+Yp/Y+lp/(1-lam)-Np/N)
        deriv = abs(kcp*(x*x-1))
        assert N < arb('-.146') and kc > arb('3.23')
        if j < 35:
            assert deriv < arb('.072')
            assert abs(Np) < 1 and abs((2-2*k)*kp) < 1
            derivmax = max(derivmax,deriv.upper())
        nmax = max(nmax,N.upper())
        kcmin = min(kcmin,kc.lower())
    print(f'Flat bounds: N <= {nmax.str(7)}, kc >= {kcmin.str(7)}, |d kc / d k_base| <= {derivmax.str(7)}.')
    mp.dps = 42
    ab = lambda L: mp.atanh(1/L)
    kl = lambda L: mp.log(1+L)/L
    f = lambda L: (2-kl(L))*(2-L*ab(L)/2)-ab(L)
    below, above = mp.findroot(f, ('1.09','1.1')), mp.exp(2)-1

    def flat_difference(a):
        L = mp.coth(a)
        lam = mp.log(1+L)/2
        k = kl(L)
        N = 1-2*lam-k*(1-lam)
        kc = k*(3-4*lam-2*k*(1-lam))/((1-lam)*(-N))
        return a-kc

    a = mp.findroot(flat_difference, ('5','6'))
    L = mp.coth(a)
    fmt = lambda x: mp.nstr(x,16)
    for label, leg in [('lower parabolic',below),('upper parabolic',above),('flat no-return cutoff',L)]:
        print(label, 'height',fmt(mp.sqrt(leg**2-1)),'ratio',fmt(ab(leg)/kl(leg)))

    def align(base):
        leg = base.coth()
        k = (1+leg).log()/leg
        lam = (1+leg).log()/2
        return base*(1-2*lam-k*(1-lam))+k*(2-k)

    def alignment_at(base):
        leg = mp.coth(base)
        k = kl(leg)
        lam = mp.log(1+leg)/2
        return base*(1-2*lam-k*(1-lam))+k*(2-k)

    assert align(arb('3.2')) > 0 and align(arb(100)) < 0
    assert arb('4.2')*(arb('3.2').coth()**2-1) < arb('.03')
    eig = mp.findroot(alignment_at, ('6','7'))
    print('Unique flat eigenvector height',fmt(1/mp.sinh(eig)))

    # Beyond k_base=100, all possible resonances are excluded uniformly.
    r = arb('0.005', '0.005')
    ell = arb('0.5','1e-80')
    leg = 2*ell
    k = (1+leg).log()/leg
    lam = (1+leg).log()/2
    scaled_tau = (1-lam)*((2-k)*ell+1)+r*(2-2*(1-lam)*(2-k))
    scaled_delta = (scaled_tau**2-4*r*r).sqrt()
    delta_times_t = scaled_delta*k/((2-k)*(1-lam)*(1-lam+2*k*r))
    ratio = (1+delta_times_t)/(1-delta_times_t)
    assert abs(ratio) < 10 and abs(ratio) > 1 and scaled_tau > 1
    print('No flat resonance when k_base >= 100: |rho| < 10, |mu| > 50.')


if __name__ == '__main__':
    symbolic()
    flat_threshold_certificates()
