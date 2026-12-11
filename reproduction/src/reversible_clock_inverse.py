"""Infer dynamics using only paired arrival times from integrated relative phase. No line-value pairing or turn tag."""
import json,sys,bisect
from pathlib import Path
from flint import arb as F,arb_series as Series
from relative_reflection_inverse import Leg,ball
from reversible_line_inverse import Line,fit_cases
from kinetic_certificate import one,e0,u,a0,b0,M0,stiff
from flux_cover import energy
zero=F(0)

class Timing:
    radius=Line.radius
    def __init__(self,d):
        leg=Leg(d['samples'],d['scale']);self.leg=leg
        eps=F(d['uniform_error']).upper();stamp=F(d['stamp_error']).upper()
        self.flow=min(leg.y)-eps;fhi=max(leg.y)+eps;self.st=stamp
        self.phase_err=eps*leg.t[-1]+2*stamp*fhi
        self.half=leg.z[-1]/2
        self.Tb=leg.t[-1]/2+ball(stamp*2); self.Xb=-leg.t[-1]/2+ball(stamp*2)
        delta=F('.15').union(F('.19'));eta=F('.8').union(F('1.2'))
        self.M=M0+delta
        self.gap=e0*((a0+b0)/2-delta/b0*(1+delta*eta/2))
    def tick(self,s):
        leg=self.leg;i=bisect.bisect_right(leg.zflt,float(s))-1
        assert leg.z[i]<s<leg.z[i+1]
        y=leg.y[i];v=leg.slopes[i];a=s-leg.z[i]
        t=leg.t[i]+2*a/(y+(y*y+2*v*a).sqrt())
        # The candidate's true center is half of its total accumulated phase.
        return t+ball(3*self.phase_err/(2*self.flow)+2*self.st)
    def TX(self,s):
        p=self.tick(self.half+s);m=self.tick(self.half-s)
        return (p-m)/2,-(p+m)/2
    def derivative_guards(self,lo,hi):
        B=zero;D=zero;P0=e0*u/2
        for i in range(48):
            r=(lo+(hi-lo)*i/48).union(lo+(hi-lo)*(i+1)/48)
            R=Series([r,one],prec=3);em=stiff(r);E=energy(r,zero).union(em)
            p=P0.union(P0+em/r**2-e0);H=E/r**2+p
            ek=Series([E,-2*r*p,-p+2*zero.union(one)*H],prec=3)
            f=1-2*self.M/R;bp=self.gap/ek-ek/(2*R)
            assert f[0]>0 and bp[0]>0
            L=bp.log()-f.log()/2
            B=max(B,abs(f[0]*L[1]).upper())
            D=max(D,abs(2*f[0]**2*L[2]+f[0]*f[1]*L[1]).upper())
        return B,D
    def estimate(self,s):
        end=s is None
        target=(self.Tb,self.Xb) if end else self.TX(s)
        vel=acc=None
        for d in map(F,('.004','.008','.016','.032','.064','.1')):
            if end:
                row=[self.TX(self.half-2*d),self.TX(self.half-d),target]
            else:row=[self.TX(s-d),target,self.TX(s+d)]
            t0,x0=row[0];t1,x1=row[1];t2,x2=row[2]
            h1=t1-t0;h2=t2-t1
            if not (h1>0 and h2>0 and x2>x0):continue
            span=t2-t0
            lo=1-(self.Xb-x0).upper() if end else self.radius(x0).lower()
            hi=one if end else self.radius(x2).upper()
            B,D=self.derivative_guards(lo,hi)
            v1=(x1-x0)/h1;v2=(x2-x1)/h2
            v=v2+ball(B*h2/2)
            if not end:v=fit_cases(v,v1+ball(B*h1/2))
            # Curvature supremum |X''|≤B and continuity of signed velocity.
            maxv=min(one,(abs(v)+B*span).upper())
            J=min(maxv,F('0.385'))*(D+2*B*B)
            # The divided-difference kernel for nonuniform nodes is nonnegative,
            # has mass one and barycenter (t0+t1+t2)/3. On the endpoint use its
            # exact mean distance; for the interior min(max widths, span) suffices.
            reach=(2*h2+h1)/3 if end else max(h1.upper(),h2.upper())
            a=2*(v2-v1)/span+ball(J*reach)
            vel=v if vel is None else fit_cases(vel,v)
            acc=a if acc is None else fit_cases(acc,a)
        assert vel is not None and abs(vel)<1
        return vel,acc/(1-vel*vel)
    def source(self):
        v,S=self.estimate(None);C=1/(1-v*v).sqrt();D=(1+2*S)/(1+2*u)
        Z=2*D/(e0/C+((e0/C)**2+4*D).sqrt())
        self.M=fit_cases((1-Z*Z)/2,self.M);self.gap=fit_cases(e0*(Z*C+e0/2),self.gap)
        return v,S
    def state(self,s):
        t,x=self.TX(s);r=self.radius(x);v,S=self.estimate(s);C=1/(1-v*v).sqrt()
        f=1-2*self.M/r;bp=f.sqrt()*C;bm=(bp**2+2*self.gap/r).sqrt()
        E=2*self.gap/(bp+bm)
        Er=E/bm*(E/(2*r**2)-C*(self.M/r**2+S)/f.sqrt())
        return [r,E/r**2,-Er/(2*r)]

def parts(x):return [x.lower().str(24),x.upper().str(24)]
def run(file,dest):
    d=json.loads(Path(file).read_text());assert 'turn_tick' not in d and d['pre']==['.01','.1']
    ob=Timing(d);q=ob.tick(ob.half);v,S=ob.source()
    res={'turn':parts(q),'m':parts(ob.M-ob.gap),'M':parts(ob.M),'states':[]}
    print('unmarked turn, launch velocity fraction, log C derivative, exterior/inner mass intervals',q.str(12),v.str(9),S.str(9),parts(ob.M),parts(ob.M-ob.gap))
    for f in ('.55','.75','.9'):
        s=(ob.half*F(f)).mid();st=ob.state(s)
        res['states'].append({'phase':s.str(35),'values':[parts(x) for x in st]})
        print('phase and R, 4pi density & pressure from receiver time differences',s.str(9),[parts(x) for x in st])
    with (Path(dest)/'result.json').open('x') as ff:json.dump(res,ff)
    print('PASS launch geometry and stresses reconstructed from paired receiver times under bounded positive reversible emission')
if __name__=='__main__':run(*sys.argv[1:])
