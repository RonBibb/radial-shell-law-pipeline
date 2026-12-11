"""Certify a finite two-tag violation of increasing effective stiffness or membership of a mixture envelope."""
import json,sys
from pathlib import Path
from flint import arb as F
from kinetic_certificate import one,e0,u

def dens_from_g(r,g,m,M):
    f=1-2*M/r
    assert g>0 and g*g<f
    bp=(f+g*g)/(2*g);gap=M-m
    return 2*gap/((bp*bp+2*gap/r).sqrt()+bp)/r**2

def line_from_dens(r,sig,m,M):
    E=sig*r*r;bp=(M-m)/E-E/(2*r);f=1-2*M/r
    return f/(bp+(bp*bp-f).sqrt())

def kernel(r,w):
    a=1+w;l=2*(1/r).log()
    return ((a*l).exp()-1)/a

def model(r,w):
    return e0+e0*(1+u/2)*kernel(r,w)

def fit(r,sigma):
    # Monotone scalar inverse: bound its two interval endpoints independently.
    out=[]
    for target in (sigma.lower(),sigma.upper()):
        lo,hi=F(0),one
        assert model(r,lo)<target<model(r,hi)
        for _ in range(130):
            x=(lo+hi)/2;v=model(r,x)
            if v>target:hi=x
            elif v<target:lo=x
            else:break
        out.append(lo.union(hi))
    return out[0].union(out[1])

def run(folder):
    for f in sorted(Path(folder).glob('*.json')):
        d=json.loads(f.read_text());r1,r2=map(F,d['r']);g1,g2=map(F,d['g']);m,M=F(d['m']),F(d['M'])
        def envelope(g):
            s=dens_from_g(r1,g,m,M);w=fit(r1,s)
            # Ascending kernel and optical ratio; endpoint bounds can be evaluated directly.
            lower=line_from_dens(r2,model(r2,w),m,M)
            t=(s-model(r1,F(0)))/(model(r1,one)-model(r1,F(0)))
            upper=line_from_dens(r2,model(r2,F(0))+t*(model(r2,one)-model(r2,F(0))),m,M)
            return w,lower,upper
        w,lo,hi=envelope(g1)
        print('case, one-tag matching constant speed squared, two-tag residual wrt lower and upper mixture line',f.stem,w.str(12),(g2-lo).str(12),(g2-hi).str(12))
        if f.stem=='single':
            assert w.contains(F('.67')) and lo.overlaps(g2) and hi>g2
        elif f.stem=='mixture':
            assert lo<g2<hi and w>F('.12') and w<F('.91')
        else:
            assert g2<lo
            # Vertical distance from the lower envelope to the actual point along the
            # worst (+ down at first, up at second) independent L-infinity perturbation.
            low,high=F(0),F('.0002')
            def dist(eps):return envelope(g1-eps)[1]-g2-eps
            while dist(high)>0:high*=2
            for _ in range(50):
                eps=(low+high)/2
                if dist(eps)>0:low=eps
                elif dist(eps)<0:high=eps
                else:break
            assert high-low<F('1e-12')
            print('sharp maximum independent absolute error at the two centered readings; half for two model-class noise balls',low.str(12),high.str(12),(low/2).str(12))
    print('PASS one-tag alias, two-tag strict nonlinear exclusions and positive mixture control')
if __name__=='__main__':run(sys.argv[1])
