"""Directed finite preparations that limit any robust two-family decision rule."""
from flint import arb as F
from kinetic_certificate import a0,b0,e0,one,u,m0,M0,stiff,kinetic,panel_integral
from flux_cover import cells

def masses(d,eta):
    return m0+a0/b0*d+(a0/b0-1)*d*d*eta/2,M0+d

def clocks(d,eta,which):
    m,M=masses(d,eta)
    E=stiff if which=='flux' else lambda r:kinetic(r,True)
    def q(r):
        e=E(r)
        return ((M-m)/e+e/(2*r))**2-1+2*m/r
    def dt(r):return 1/q(r).sqrt()
    return [panel_integral(dt,F(a),one,256) for a in ('.9','.8')]

def segment(d,eta,which):
    m,M=masses(d,eta)
    for r in cells('.8','1',768):
        e=stiff(r) if which=='flux' else kinetic(r,True)
        bm=(M-m)/e+e/(2*r)
        bp=(M-m)/e-e/(2*r)
        v=bm**2-1+2*m/r
        # At equal r in the common vacuum the interior dust has the larger Lorentz root.
        mu=d*eta.sqrt()
        dust=(m-m0)/mu-mu/(2*r)
        assert bp>0 and v>0 and dust>bm and 1-2*M/r>0,(r,d,eta,bp,v,dust-bm)

def main():
    target=clocks(F('.168'),one,'particles')
    print('target monoangular, xi=1, delta=.168',target)
    for eta in cells('.25','.9',64):
        segment(F('.175'),eta,'flux')
    segment(F('.168'),one,'particles')
    a=clocks(F('.175'),F('.25'),'flux')
    b=clocks(F('.175'),F('.9'),'flux')
    print('finite Maxwell timing endpoints d=.175 eta=.25, .9',a,b)
    assert all(lo<t<hi for lo,t,hi in zip(a,target,b))
    print('PASS individual clocks each coincide exactly for two distinct physical material/source pairs by continuity')
    # High finite boost pair, equal l-infinity deviations to two significant digits.
    eta=F('.001')
    p=F('.175')
    m=F('.148')
    for d,kind in ((p,'flux'),(m,'particles')):segment(d,eta,kind)
    t1,t2=clocks(p,eta,'flux'),clocks(m,eta,'particles')
    print('finite near pair',p,m,eta,t1,t2,'half max clock distance',max(abs(x-y) for x,y in zip(t1,t2))/2)
if __name__=='__main__':main()
