"""Generate synthetic binary threshold bounds from the two anchored actions. No radial-law fields go to the observation file."""
import json
from pathlib import Path
import sys
import mpmath as mp
from flint import arb as F,arb_series as S,ctx
from flux_cover import energy,cells
from kinetic_certificate import a0,b0,m0,M0,one
ctx.prec=240

def guess(c):
    f=mp.mpf;a=mp.sqrt(f('.98'));b=mp.sqrt(f('.8'));e=a-b;u=(1/(a*b)-1)/2;c=f(c)
    def w(r,d):
        k=r**-4
        E=r*r*(e+e*(2+u)/2*(k-1)/(1+mp.sqrt(c+(1-c)*k)))
        m=f('.01')+a/b*d+(a/b-1)*d*d/2;M=f('.1')+d
        y=E**2/r
        return E**2-y*y/4-(m+M)*y-(M-m)**2
    r,d=mp.findroot(lambda r,d:(w(r,d),mp.diff(lambda z:w(z,d),r)),(f('.655'),f('.168')))
    return mp.nstr(f('.11')+(1+a/b)*d+(a/b-1)*d*d/2,45)

def W(r,s,c):
    e=energy(r,c);y=e*e/r
    return e*e-y*y/4-s*y
def j(r,s,c):return W(S([r,one],prec=3),s,c)
def peak(s,c):
    l,r=F('.635'),F('.675')
    assert j(l,s,c)[1]>0>j(r,s,c)[1]
    for _ in range(150):
        z=(l+r)/2
        g=j(z,s,c)[1]
        if g>0:l=z
        elif g<0:r=z
        else:break
    return l.union(r)

def certify_patch(sc,c):
    ss=(sc-F('.0005')).union(sc+F('.0005'))
    for r in cells('.620','.635',200):
        assert j(r,ss,c)[1]>0
    for r in cells('.635','.675',512):
        assert j(r,ss,c)[2]<0
    for r in cells('.675','.85',1500):
        assert j(r,ss,c)[1]<0,(r,j(r,ss,c)[1])
    xm=W(peak(sc,c),sc,c)
    # A uniform lower bound for the max via just one fixed radius for all sources.
    xlo=W(F('.655'),ss,c).lower()
    for r in cells('.85','1',1200):
        assert W(r,ss,c)<xlo
    return xm

def physical(s,x,c):
    # At exact threshold there is no finite deep arrival. Check physical sources
    # and open margins; x perturbations with either sign are then admissible.
    gap=x.sqrt();m,M=(s-gap)/2,(s+gap)/2
    d=M-M0;eta=2*(m-m0-a0/b0*d)/((a0/b0-1)*d*d)
    assert d>0 and d<F('.175') and eta>0 and eta<F(100)/81,(s,d,eta)
    mu=d*eta.sqrt();lo=[one]*3
    for r in cells('.62','1',384):
        e=energy(r,c);bi=gap/e+e/(2*r)
        roots=(gap/e-e/(2*r),1-2*M/r,(m-m0)/mu-mu/(2*r)-bi)
        assert all(v>0 for v in roots),(r,roots)
        lo=[min(a,v.lower()) for a,v in zip(lo,roots)]
    return d,eta,lo

def run(cname,dirname):
    mp.mp.dps=64
    base=guess(cname);sc=F(base);c=F(cname)
    certify_patch(sc,c)
    data=[]
    for h in ('-.0005','-.0001','-.00001','0','.00001','.0001','.0005'):
        s=sc+F(h);r=peak(s,c);x=W(r,s,c)
        d,eta,lo=physical(s,x,c)
        assert x.rad()<F('1e-40'),x
        # Round the physical boundary outward to rational intervals on the observation side.
        scale=10**34
        l=int((x*scale).lower().floor().unique_fmpz());rr=l+2
        assert x>F(l)/scale and x<F(rr)/scale
        data.append({'offset':h,'x_lower_numerator':l,'x_upper_numerator':rr})
        print('s offset, delta, eta, signed roots and separation minima',h,d.str(11),eta.str(11),[v.str(5) for v in lo])
    out={'s_base':base,'x_denominator':10**34,'rows':data,'marker':'0.62','launch':'1'}
    dest=Path(dirname)/'observations.json'
    with dest.open('x') as f:json.dump(out,f,indent=2)
    print('PASS first-passage threshold observations without supplying hidden radial positions or energies')
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
