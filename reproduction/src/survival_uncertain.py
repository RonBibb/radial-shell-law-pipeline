"""Measurement floor and worst-source geometry for the sharp single-dwell softness cap."""
from flint import arb as F,arb_series as S
from kinetic_certificate import A,C,stiff,one,a0,b0,m0,M0
from flux_cover import energy,cells
from critical_survival import Survival

def corner(case,dd,de,which):
    dc=(case.s+case.X.sqrt())/2-M0
    # The reference source is the prepared solution at eta=1. Its center sum is rounded
    # to 45 decimals; retain the induced nonzero tiny discrepancy exactly.
    mc=(case.s-case.X.sqrt())/2
    ec=2*(mc-m0-a0/b0*dc)/((a0/b0-1)*dc*dc)
    d=dc+which*dd;eta=ec-which*de
    m=m0+a0/b0*d+(a0/b0-1)*d*d*eta/2;M=M0+d
    return d,eta,m+M,(M-m)**2
def soft_params(case,J):
    r=case.r;z=(J/2).exp()
    return r,r*z
def gap_mid(R,case,J,s,x):
    r,b=soft_params(case,J)
    E=A*R*R+2*C/b**2-C*R*R/b**4
    Y=E*E/R
    return x+s*Y+Y*Y/4-E*E
def midroot(case,J,s,x):
    r,b=soft_params(case,J)
    def jet(R):return gap_mid(S([R,one],prec=3),case,J,s,x)
    lo,hi=r.upper(),b.lower()
    assert jet(lo)[1]<0<jet(hi)[1]
    for _ in range(125):
        z=(lo+hi)/2
        if jet(z)[1]>0:hi=z
        elif jet(z)[1]<0:lo=z
        else:break
    return lo.union(hi)
def worst_support(case,dd,de):
    d0,eta0,s0,x0=corner(case,dd,de,-1)
    d1,eta1,s1,x1=corner(case,dd,de,1)
    d=d0.union(d1);eta=eta0.union(eta1)
    m=m0+a0/b0*d+(a0/b0-1)*d*d*eta/2;M=M0+d
    g=M-m;der=a0/b0+(a0/b0-1)*d*eta
    lb=[one]*3
    for R in cells('.62','1',512):
        el=energy(R,F(0));eu=stiff(R)
        # Q_eta sign is strictly negative by the exterior root. Q_delta>0 checked at worst E.
        v=(1+der)/R-2*g*(der-1)/el**2
        bp=g/eu-eu/(2*R)
        dust=(m-m0)/(d*eta.sqrt())-d*eta.sqrt()/(2*R)-g/el-el/(2*R)
        vals=(v,bp,dust)
        assert all(a>0 for a in vals)
        lb=[min(a.lower(),b) for a,b in zip(vals,lb)]
    return d0,eta0,s0,x0,lb
def find_floor(case,s,x):
    det=case.X-x-(s-case.s)*stiff(case.r)**2/case.r
    v=det.sqrt()*F(18) # initialization only
    lo=v/2;hi=v*2
    def crit(J):
        rr=midroot(case,J,s,x)
        return gap_mid(rr,case,J,s,x)
    assert crit(lo)<0<crit(hi)
    for _ in range(65):
        mid=(lo+hi)/2
        if crit(mid)>0:hi=mid
        elif crit(mid)<0:lo=mid
        else:break
    return lo.union(hi)
def full_check(case,J,s,x):
    r,b=soft_params(case,J)
    # For this finite witness the entire soft interval is concave in H, with inner/outer
    # shoulders having a stationary-point-free neighborhood of the optimizing peak.
    for k0 in range(128):
        U=F(k0).union(F(k0+1))/128
        R=r+(b-r)*U
        jet=gap_mid(S([R,one],prec=3),case,J,s,x)
        assert jet[2]>0
    def testjet(R,inner):
        v=S([R,one],prec=3)
        q=(-J).exp()
        E=(A+C*q*(1-q)/r**4)*v*v+C*q/(v*v) if inner else stiff(v)
        y=E*E/v
        return x+s*y+y*y/4-E*E
    for inner,low,top in ((True,case.a,r),(False,b,one)):
        for i in range(800):
            # Near r,b use value and derivative at a point plus concavity rather than interval height.
            ll=low+(top-low)*i/800
            hh=low+(top-low)*(i+1)/800
            R=ll.union(hh)
            q=testjet(R,inner)
            if q[0]>0:continue
            left,right=testjet(ll,inner),testjet(hh,inner)
            if right[0]>0 and (q[1]<0 or (q[2]>0 and right[1]<0)):continue
            if left[0]>0 and (q[1]>0 or (q[2]>0 and left[1]>0)):continue
            raise ValueError((inner,R,q[0],q[1],q[2]))
    assert testjet(r,True)[0]>0 and testjet(b,False)[0]>0
def main(fn,pairs):
    case=Survival(fn)
    for pair in pairs:
        dd,de=map(F,pair.split(','))
        d,eta,s,x,lb=worst_support(case,dd,de)
        floor=find_floor(case,s,x)
        full_check(case,floor,s,x)
        print('physical errors in delta,eta; worst corner; guaranteed infinite-wait J floor',dd.str(8),de.str(8),d.str(13),eta.str(13),floor.str(14))
        print('positive source monotonicity, branch and dust guard lower bounds',[v.str(8) for v in lb])
    print('PASS attainable uncertainty floors from actual worst physical source')
if __name__=='__main__':
    import sys
    main(sys.argv[1],sys.argv[2:])
