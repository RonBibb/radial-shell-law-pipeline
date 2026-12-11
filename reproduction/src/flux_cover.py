"""Directed first-excursion gates for the anchored magnetic Born–Infeld family."""
from flint import arb as F, arb_series as S
from kinetic_certificate import A,C,e0,one,a0,b0,m0,M0,m,M,panel_integral,static,speed
def energy(r,c):
    k=1/r**4
    return (e0+2*C*(k-1)/(1+(c+(1-c)*k).sqrt()))*r*r
def H(r,c,mi=m,mo=M):
    return static(r,energy(r,c),mi)-mo
def jet(r,c):return H(S([r,one],prec=3),c)
def cells(s,t,n):
    lo,hi=F(s),F(t)
    for i in range(n):
        yield (lo+(hi-lo)*i/n).union(lo+(hi-lo)*(i+1)/n)
def derivative_signs():
    # Full physical collar for any anchor c0 in [0,1]: bound with the limiting laws.
    margins=[one]*4
    for r in cells('.60','1',2048):
        emax=energy(r,one)
        emin=energy(r,F(0))
        bp=(M-m)/emax-emax/(2*r)
        bm=(M-m)/emin+emin/(2*r)
        bounds=(bp,(1-2*m/r).sqrt()-emax/r,(m-m0)/F('.168')-F('.168')/(2*r)-bm,1-2*M/r)
        assert all(v>0 for v in bounds),(r,bounds)
        margins=[min(x.upper(),y.lower()) for x,y in zip(margins,bounds)]
    print('physical collar minima outer root, static derivative, dust gap, exterior lapse',margins)
    # Entire high-stiffness region. Cover only the conditional geometry needed:
    # heights away from the saddle and strict concavity inside the peak band.
    for c in cells('.98829','1',24):
        for r in cells('.636','.669',192):
            assert jet(r,c)[2]<0,(r,c,jet(r,c)[2])
        assert jet(F('.636'),c)[1]>0>jet(F('.669'),c)[1]
        for r in cells('.60','.636',256):
            assert jet(r,c)[1]>0,(r,c)
        for r in cells('.669','.79',1000):
            assert jet(r,c)[1]<0,(r,c)
        for r in cells('.79','1',2200):
            assert H(r,c)<0,(r,c,H(r,c))
        for r in cells('1','1.30',1536):
            assert jet(r,c)[1]>0,(r,c,jet(r,c)[1])
        assert H(F('1.30'),c)>0
    print('PASS unique inner peak, allowed middle and simple outer wall for reflected branch')
def root_at(c):
    l,r=F('.636'),F('.669')
    for _ in range(83):
        mid=(l+r)/2
        d=jet(mid,c)[1]
        if d>0:l=mid
        elif d<0:r=mid
        else:break
    return l.union(r)
def main():
    derivative_signs()
    cs=[F('.988297751596'),F('.988297751599')]
    assert H(root_at(cs[0]),cs[0])<0<H(root_at(cs[1]),cs[1])
    c=cs[0].union(cs[1])
    # A common root bracket for the whole c enclosure, independent of monotonic root location.
    lb,rb=F('.65598726'),F('.65598732')
    assert jet(lb,c)[1]>0>jet(rb,c)[1]
    r=lb.union(rb)
    speedjet=speed(S([r,one],prec=3),energy(S([r,one],prec=3),c))
    ly=speedjet[2].sqrt()
    dc=H(r,S([c,one],prec=2))[1]
    dmdd=a0/b0+(a0/b0-1)*F('.168')
    ddelta=(1-energy(r,c)/(r*(1-2*m/r).sqrt()))*dmdd-1
    assert dc>0>ddelta and ly>0
    time=panel_integral(lambda x:1/speed(x,energy(x,c)).sqrt(),F('.8'),one,1024)
    print('critical c0, inner radius, transit .80, proper saddle rate, dc at peak, impact slope, ddelta_star/dc0',c,r,time,ly,dc,ddelta,-dc/ddelta)
    print('critical one-leg dwell coefficient',1/(2*ly),'through-collar',1/ly)
    for x in (F('.98'),F('.99'),one):
        B=H(root_at(x),x) if x>=F('.98829') else None
        T=panel_integral(lambda rad:1/speed(rad,energy(rad,x)).sqrt(),F('.8'),one,1024)
        print('known-law sample, transit, peak (if covered)',x,T,B)
    print('PASS sharp action-family first-excursion switch')
if __name__=='__main__':main()
