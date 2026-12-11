"""Infer both shell masses, stress and carrier from a calibrated receiver at known radius."""
import json
from pathlib import Path
import sys
from flint import arb as F
from reversible_line_inverse import Line,fit_cases,ball,one,e0,u

class Detector(Line):
    def __init__(self,d):
        super().__init__(d)
        num,den=d['receiver_radius']
        self.D=F(num)/den
        self.rate=None

    def pair(self,s):
        x,l,p=super().pair(s)
        if self.rate is None:return x,l,p
        return x/self.rate,l,p*self.rate**2

    def source(self):
        rate_prior=(1-2*self.M/self.D).sqrt()
        derivative=None
        for h in ('.0005','.001','.002','.004','.008','.016','.03'):
            x,l,_=self.pair(self.Sb-F(h))
            dx=self.Xb-x
            assert dx>0
            K=self.curvature(1-(dx/rate_prior).upper(),one)/rate_prior**2
            bound=(self.Lb-l)/dx+ball(K*dx/2)
            derivative=bound if derivative is None else fit_cases(derivative,bound)
        alpha=1/self.D
        def solve(s,d):
            lo=F(0)
            hi=F(1)
            def res(z):
                return ((1+2*u)*(z*z+d*z)-1)/(1-alpha+alpha*z*z).sqrt()-2*s
            assert res(lo)<0<res(hi)
            for _ in range(100):
                mid=(lo+hi)/2
                value=res(mid)
                if value<0:lo=mid
                elif value>0:hi=mid
                else:break
            return lo.union(hi)
        d=e0/self.Cb
        Z=solve(derivative.lower(),d.upper()).union(solve(derivative.upper(),d.lower()))
        self.M=fit_cases((1-Z**2)/2,self.M)
        self.gap=fit_cases(e0*(Z*self.Cb+e0/2),self.gap)
        self.rate=(1-2*self.M/self.D).sqrt()
        self.Xb=self.Xb/self.rate
        return self.M-self.gap,self.M

def run(file,dest):
    data=json.loads(Path(file).read_text())
    obs=Detector(data)
    m,M=obs.source()
    def parts(x):return [x.lower().str(24),x.upper().str(24)]
    result={'m':parts(m),'M':parts(M),'rate':parts(obs.rate),'states':[]}
    print('known D, recovered proper normalization, full m/M widths',obs.D.str(10),parts(obs.rate),[float(2*x.rad()) for x in (m,M)])
    for frac in ('.35','.55','.75','.9'):
        s=(obs.Sb*F(frac)).mid()
        state=obs.state(s)
        result['states'].append({'phase':s.str(34),'bands':[parts(x) for x in state]})
    with (Path(dest)/'inferred.json').open('x') as f:json.dump(result,f)
    print('PASS finite static receiver inverse used measured local line and known detector radius')
if __name__=='__main__':run(*sys.argv[1:])
