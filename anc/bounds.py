"""Closed rational boxes for the trace, both ladder cutoffs and the square twist."""
from flint import arb, ctx
from rectangles import kappa
def check():
    ctx.prec=170
    assert kappa(arb('.34856745835938'))>1>kappa(arb('.34856745835939'))
    for i in range(3485,10000):
        q=arb(i)/10000+arb('.00005','.00005')
        c=(1+q*q).sqrt()
        k=kappa(q)
        # k=(asinh(1/q)+asinh(q))/(2c).
        kp=(1-1/q)/(2*c*c)-k*q/(c*c)
        u=2-2*q*k
        z=2-2*k
        t=u*z-2
        tp=-2*(k+q*kp)*z-2*u*kp
        assert t<arb('-1.4307')
        if i<6000: assert tp>0
        if i>=4700: assert t>-arb(3).sqrt()
        if i<4700: assert u*(2-t)>4
        if i>=5600: assert t>-2*(arb.pi()/5).cos()
    print('Threshold bracket, trace derivative and ladder endpoint tests: 6515 boxes.')
    d=arb(3).log()/2
    t=2-d
    t=t**3-3*t
    assert -2<t<-1
    print('Equilateral three-sector trace',t)
