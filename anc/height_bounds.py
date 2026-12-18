"""Sign brackets for the transition heights."""
from flint import arb,ctx
def check():
    ctx.prec=180
    def signs(h):
        L=(1+h*h).sqrt()
        k=(1+L).log()/L
        a=(1/L).atanh()
        lam=L*k/2
        N=1-2*lam-k*(1-lam)
        return ((2-k)*(2-L*a/2)-a, lam-1,
                k*(3-4*lam-2*k*(1-lam))/((1-lam)*(-N))-a,
                a*N+k*(2-k))
    for j,(l,r) in enumerate([('.45217674691976','.45217674691977'),
                              ('6.31031202360730','6.31031202360731'),
                              ('.01171490436503','.01171490436504'),
                              ('.00405306158510','.00405306158511')]):
        assert signs(arb(l))[j]<0<signs(arb(r))[j]
        print('Height bracket',j+1,l,r)
    assert arb('3.2').coth()<arb('1.0035')
    assert 2/((arb(200).exp())-1)<arb('1e-80')
    def k(q):
        c=(1+q*q).sqrt()
        return ((c+1)*(c+q)/q).log()/(2*c)
    assert k(arb('.34856745835938'))>1>k(arb('.34856745835939'))
    assert arb('.35')*(1+(3/arb('.35')).log())**2/4<1
    print('Rectangle threshold and saddle bound verified.')
