"""Certify compatible first-mark time by a uniform inner-switch bracket."""
import sys,time
from range_cauchy import local_coeffs,pn,arb
from flint import arb_series
from missed_join_finite import (one,outer_constraints,outer,inner,mid,mass,M,w0,
    original_state,endpoint_density,advance,square,core_time,bands)
_,S0=outer_constraints(mass,[arb(0)]*4)
TIME,_=core_time(mass,S0,w0,arb('.712').union(arb('.715')))
ERR=arb('.0000000004')
def do(c,r,guard,detail=False):
    p=local_coeffs(c)
    t=arb(0,r.upper());eta=c+t
    *x,w=pn(p,t);x=[v+arb(0,ERR.upper()) for v in x]
    assert max(x[2:])<1 and inner<arb('.88')+x[0]<mid
    if eta.lower()>arb('.000025'): assert min(x[2:])>0
    # The first 0.00005 of the offset has a separate endpoint derivative certificate.
    m=mass-eta
    rho=endpoint_density(outer,original_state(outer)[0],m)
    h=original_state(outer)[2]+x[1]
    # Check causal margins at launch, energy and branch across all outer material cells.
    def phys(ra,rb,cp,rho,h):
        for k in range(32):
            u=(arb(k)/32).union(arb(k+1)/32);rad=rb+(ra-rb)*u
            d,hh=advance(ra,rad,cp,rho,h);e=d.v*rad*rad;b=(M-m)/e-e/(2*rad)
            assert d.v>0 and hh.v>0 and b>0 and square(b)>1-2*M/rad
    dl,hl=advance(outer,one,one,rho,h)
    assert hl.v>dl.v and hl.v<2*dl.v
    phys(outer,one,one,rho,h)
    for a,b,cp,_ in bands(x):
        phys(a,b,cp,rho,h);rho,h=advance(a,b,cp,rho,h);rho,h=rho.v,h.v
    # Use the known density at .85 exactly for each outer root.
    state=(endpoint_density(inner,original_state(inner)[0],m),h)
    wl,wr=w-guard,w+guard
    assert wr<inner and wl>arb('.80')
    def clock(wbox, duration=True):
        rw,hw=advance(inner,wbox,arb(0),*state)
        A=rw.v-hw.v/2;B=hw.v*square(square(wbox))/2
        def q(rad):
            e=A*square(rad)+B/square(rad);u=(M-m)/e-e/(2*rad)
            return square(u)-1+2*M/rad
        # Bracketing the sign change reduces the initial interval slope dependency.
        left,right=arb('.675'),arb('.74');assert q(left)<0<q(right)
        for _ in range(15):
            a=(2*left+right)/3;b=(left+2*right)/3
            qa,qb=q(a),q(b)
            if qa<0:left=a
            if qb>0:right=b
        if duration:return core_time(m,state,wbox,left.union(right))
        assert right < wbox and left>2*M
        # One simple turning root, a continuous function of w, followed by Q>0.
        def positive_between(a,b,pred,n=48):
            for j in range(n):
                u=(arb(j)/n).union(arb(j+1)/n)
                if not pred(a+(b-a)*u):
                    assert n<256,(a,b,j,n)
                    positive_between(a+(b-a)*(arb(j)/n),a+(b-a)*(arb(j+1)/n),pred,256)
        cut=right+arb('.01')
        def turning(rad):
            e=A*square(rad)+B/square(rad)
            return e>0 and (M-m)/e-e/(2*rad)>0 and q(arb_series([rad,1],prec=2))[1]>0
        def ordinary(rad):
            e=A*square(rad)+B/square(rad)
            return e>0 and (M-m)/e-e/(2*rad)>0 and q(rad)>0
        positive_between(left,cut,turning)
        positive_between(cut,wbox,ordinary)
        phys(inner,wbox,arb(0),state[0],state[1])
    tl,_=clock(wl);tr,_=clock(wr)
    if detail:print('half-time residuals',float((tl-TIME).lower()),float((tl-TIME).upper()),float((tr-TIME).lower()),float((tr-TIME).upper()),flush=True)
    if not(tl>TIME>tr or tr>TIME>tl):return False
    # Range cells ensure the turn and its half-time remain regular for *every* switch.
    for i in range(24):
        wa=wl+(wr-wl)*i/24;wb=wl+(wr-wl)*(i+1)/24
        clock(wa.union(wb),False)
    return True
if __name__=='__main__':
    c,r,guard=map(arb,sys.argv[1:4]);print('pass',do(c,r,guard,True))
