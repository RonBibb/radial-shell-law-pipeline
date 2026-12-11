"""Reconstruct masses, radius, intrinsic line and stress with an unknown reversible carrier; hidden truth excluded."""
import bisect,json,sys
from pathlib import Path
from flint import arb as F,arb_series as Series,ctx
from kinetic_certificate import one,e0,u,a0,b0,m0,M0,stiff
from flux_cover import energy
from relative_reflection_inverse import Leg,ball
ctx.prec=220
zero=F(0)
def fit_cases(a,b):
    if not a.overlaps(b): raise ValueError(('inconsistent enclosures',a,b))
    return a.intersection(b)

def Lpair(p,m):
    return ((p-m)**2/(4*p*m)+1).log()/2

class Line:
    def __init__(self,d):
        index=next(i for i,(t,g) in enumerate(d['samples']) if t==d['turn_tick'])
        self.plus=Leg(d['samples'][index:],d['scale'])
        self.minus=Leg(d['samples'][index::-1],d['scale'])
        self.eps=F(d['uniform_error']).upper();self.te=F(d['stamp_error']).upper()
        f=self.plus.y+self.minus.y
        self.flow=min(f)-self.eps;self.fhi=max(f)+self.eps
        for leg in (self.plus,self.minus):leg.tflt=list(map(float,leg.t))
        self.Xb=(self.minus.t[-1]-self.plus.t[-1])/2+ball(self.te*2)
        fp=self.plus.y[-1]+ball(self.eps);fm=self.minus.y[-1]+ball(self.eps)
        self.Lb=Lpair(fp,fm);self.Cb=self.Lb.exp()
        self.Sb=(self.minus.z[-1]+self.plus.z[-1])/2
        d=F('.15').union(F('.19'));eta=F('.8').union(F('1.2'))
        self.M=M0+d
        self.gap=e0*((a0+b0)/2-d/b0*(1+d*eta/2))
    def single(self,leg,s):
        i=bisect.bisect_right(leg.zflt,float(s))-1
        assert leg.z[i]<s<leg.z[i+1]
        y=leg.y[i];v=leg.slopes[i];area=s-leg.z[i]
        f=(y*y+2*v*area).sqrt()
        t=leg.t[i]+2*area/(y+f)
        terr=((self.eps*t+self.fhi*self.te)/self.flow).upper()
        assert t-terr>0 and t+terr<leg.t[-1]
        n=bisect.bisect_left(leg.tflt,float(t-terr))-1
        j=bisect.bisect_right(leg.tflt,float(t+terr))
        l=max(abs(a).upper() for a in leg.slopes[max(0,n):j+1])
        return f+ball(self.eps+l*terr),t+ball(terr)
    def pair(self,s):
        fp,tp=self.single(self.plus,s);fm,tm=self.single(self.minus,s)
        return (tm-tp)/2,Lpair(fp,fm),fp*fm
    def curvature(self,lo,hi):
        B=F(0);P0=e0*u/2
        for i in range(64):
            r=(lo+(hi-lo)*i/64).union(lo+(hi-lo)*(i+1)/64)
            R=Series([r,one],prec=3);em=stiff(r);E=energy(r,zero).union(em)
            p=P0.union(P0+em/r**2-e0);H=E/r**2+p
            er=-2*r*p;err=-2*p+4*zero.union(one)*H
            ek=Series([E,er,err/2],prec=3)
            f=1-2*self.M/R;bp=self.gap/ek-ek/(2*R)
            assert f[0]>0 and bp[0]>0
            l=bp.log()-f.log()/2
            B=max(B,abs(2*f[0]**2*l[2]+f[0]*f[1]*l[1]).upper())
        return B
    def source(self):
        deriv=None
        for t in ('.0005','.001','.002','.004','.008','.016','.03'):
            x,l,_=self.pair(self.Sb-F(t));dx=self.Xb-x
            assert dx>0
            K=self.curvature(1-dx.upper(),one)
            test=(self.Lb-l)/dx+ball(K*dx/2)
            deriv=test if deriv is None else fit_cases(deriv,test)
        D=(1+2*deriv)/(1+2*u);e=e0/self.Cb
        Z=2*D/(e+(e*e+4*D).sqrt())
        self.M=fit_cases((1-Z*Z)/2,self.M)
        self.gap=fit_cases(e0*(Z*self.Cb+e0/2),self.gap)
        return self.M-self.gap,self.M,deriv
    def radius(self,x):
        d=self.Xb-x
        assert d>0
        def root(m,y):
            lo=2*m+(1-2*m)*(-1-(y+1)/(2*m)).exp();hi=one
            def val(r):return 1-r+2*m*((1-2*m)/(r-2*m)).log()
            assert val(lo)>y and y>0
            for i in range(86):
                z=(lo+hi)/2;q=val(z)
                if q>y:lo=z
                elif q<y:hi=z
                else:break
            return lo.union(hi)
        return root(self.M.lower(),d.upper()).union(root(self.M.upper(),d.lower()))
    def state(self,s):
        X,L,P=self.pair(s);r=self.radius(X);f=1-2*self.M/r
        carrier=(P/f).sqrt();C=L.exp();bp=f.sqrt()*C
        bm=(bp**2+2*self.gap/r).sqrt();E=2*self.gap/(bp+bm)
        deriv=None
        for step in ('.0005','.001','.002','.004','.008','.016'):
            xm,lm,_=self.pair(s-F(step));xp,lp,_=self.pair(s+F(step))
            dx=xp-xm
            if not dx>0:continue
            r0=self.radius(xm);r1=self.radius(xp)
            K=self.curvature(r0.lower(),r1.upper())
            test=(lp-lm)/dx+ball(K*max((X-xm).upper(),(xp-X).upper()))
            deriv=test if deriv is None else fit_cases(deriv,test)
        assert deriv is not None
        B_R=C*(self.M/r**2+deriv)/f.sqrt()
        Er=E/bm*(E/(2*r*r)-B_R)
        return [r,carrier,E/r**2,-Er/(2*r)]

def run(file,dest):
    d=json.loads(Path(file).read_text());assert d['pre']==['.01','.1'] and d['delta_range']==['.15','.19'] and d['eta_range']==['.8','1.2']
    z=Line(d)
    m,M,der=z.source()
    def parts(x):return [x.lower().str(23),x.upper().str(23)]
    print('post m and M, launch d(log C)/dX',m.str(10),M.str(10),der.str(10))
    result={'m':parts(m),'M':parts(M),'states':[]}
    for frac in ('.35','.55','.75','.9'):
        s=(z.Sb*F(frac)).mid();state=z.state(s)
        print('relative phase, recovered radius, carrier, 4pi density and pressure',s.str(10),[x.str(10) for x in state])
        result['states'].append({'phase':s.str(34),'bands':[parts(x) for x in state]})
    with (Path(dest)/'inferred.json').open('x') as f:json.dump(result,f)
    print('PASS reversible unknown emission recovered with static launch and same-radius return; no true carrier or post mass inputs')
if __name__=='__main__':run(*sys.argv[1:])
