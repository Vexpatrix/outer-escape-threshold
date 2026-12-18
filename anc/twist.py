"""Extract the second-order Birkhoff twist from homogeneous jets."""

import numpy as np
from mpmath import mp


def shape(r1, r2, angle1, angle2):
    p = [mp.mpc(1), r1*mp.expj(angle1), r2*mp.expj(angle2)]
    return p + [-z for z in p]


def kappa(points, i):
    a = points[i]
    rays = [points[i]-points[i-1], points[(i+1)%6]-points[i]]
    args = [(a.conjugate()*(-1j*r)).imag/(abs(a)*abs(r)) for r in rays]
    return (mp.atanh(args[1])-mp.atanh(args[0]))/(2*abs(a))


def cube_coefficient(points):
    kap = float(kappa(points,0))
    order = (0,5,4,3)
    corners = [(float(abs(points[j]-points[i])), float(abs(points[i])**2),
                float(abs(points[j])**2-abs(points[i])**2)) for i,j in zip(order,order[1:])]
    matrices = [np.array([[1,-1],[kap*s,1-kap*s]]) for s,c,d in corners]
    B = np.linalg.multi_dot(matrices[::-1])
    eig, left = np.linalg.eig(B.T)
    idx = np.argmax(eig.imag)
    lam = eig[idx]
    assert abs(lam.imag) > 0 and abs(lam**3-1) > 1e-4
    change = np.stack((left[:,idx].real,left[:,idx].imag))
    if np.linalg.det(change) < 0:
        change[1,:] *= -1
        lam = lam.conjugate()
    change /= np.sqrt(np.linalg.det(change))
    inverse = np.linalg.inv(change)

    def jets(w):
        x = inverse @ np.array([w.real,w.imag])
        y, z = np.zeros(2), np.zeros(2)
        for (side, c2, delta), A in zip(corners,matrices):
            u = x[0]-x[1]
            v = y[0]-y[1]
            quad = np.array([0, -kap**2*delta*u**2/2])
            variation = np.array([0, -kap**2*delta*u*v])
            cube = np.array([-kap**2*delta*u**3/6,
                             kap**3*side*(2*c2/3+delta/2)*u**3+kap**2*delta*x[1]*u**2/2])
            x, y, z = A@x, A@y+quad, A@z+variation+cube
        return complex(*(change@y)), complex(*(change@z))

    roots = np.exp(2j*np.pi*np.arange(16)/16)
    vals = [jets(w) for w in roots]
    degrees = [(2,0),(1,1),(0,2)]
    coefficients = {}
    for m,n in degrees:
        v = np.mean([val[0]*w**(n-m) for w,val in zip(roots,vals)])
        coefficients[m,n] = v/(lam-lam**(m-n))

    def deriv(w, v):
        return (2*coefficients[2,0]*w*v + coefficients[1,1]*(w*v.conjugate()+w.conjugate()*v)
                +2*coefficients[0,2]*w.conjugate()*v.conjugate())

    coefficient = np.mean([(cube+deriv(lam*w,quad))/w for w,(quad,cube) in zip(roots,vals)])
    normalized = (lam.conjugate()*coefficient)/(2*np.pi**2)
    assert abs(normalized.real) < 3e-12
    return np.trace(B), normalized.imag


def run():
    mp.dps = 45
    cases = [
        (1,1,1.0472,2.0944), (1.05,1,.989658,1.97932), (.95,1,1.09987,2.19975),
        (1.04,1.04,1.08809,2.05351), (.97,1.02,1.12611,2.17939), (1.03,.97,.9514,1.99137),
        (1,1.2,1.61981,2.3807), (1.1,1.25,1.56704,2.26365), (.8,.95,1.08137,2.4502),
        (.75,1.05,1.48538,2.59934), (1.15,.88,.613518,1.44337), (1.3,1.1,.750807,1.29466),
        (1.25,1,.627516,1.25503), (.6,1,1.38976,2.77952), (1.05,.62,.337348,1.40885),
        (1.7,1.6,.978023,1.29466), (.9,.65,.36399,2.35464), (1,.5,.231222,1.68641),
        (2,2,1.45519,1.68641), (1,.4,.114536,1.62806), (1,.36,.07233,1.60696),
        (1,.34,.0523165,1.59695), (1,.32,.0330931,1.58734),
    ]
    for r1,r2,a,b in cases:
        r1,r2 = mp.mpf(str(r1)),mp.mpf(str(r2))

        def residual(a,b):
            p = shape(r1,r2,a,b)
            k = kappa(p,0)
            return kappa(p,1)-k,kappa(p,2)-k

        a,b = mp.findroot(residual,(a,b))
        assert max(abs(x) for x in residual(a,b)) < mp.mpf('1e-38')
        tr, twist = cube_coefficient(shape(r1,r2,a,b))
        assert -2 < tr < -1 and twist > 0
        print(f'{float(r1):.2f} {float(r2):.2f} trace {tr:.7f}  n^2 twist {twist:.8f}')


if __name__ == '__main__':
    run()
