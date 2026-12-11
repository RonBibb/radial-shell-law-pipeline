"""Infer true carrier, exterior mass and turn radius using only one relative spectral record and reflection marker."""
import bisect,json,sys
from pathlib import Path
from flint import arb as F,ctx
ctx.prec=200
one=F(1)
def ball(x):return F(0,abs(x).upper())

class Leg:
    def __init__(self,rows,unit):
        self.t=[F(abs(u))/unit for u,g in rows]
        self.y=[F(g)/unit for u,g in rows]
        self.z=[F(0)];self.j=[F(0)];self.slopes=[]
        for i in range(len(rows)-1):
            u,v=self.y[i:i+2];d=self.t[i+1]-self.t[i]
            assert d>0 and min(u,v)>0
            self.slopes.append((v-u)/d)
            self.z.append(self.z[-1]+d*(u+v)/2)
            self.j.append(self.j[-1]+d*(u*u+u*v+v*v)/3)
        self.zflt=[float(z) for z in self.z]
    def point(self,s,eps,jitter,flow,fhi):
        i=bisect.bisect_right(self.zflt,float(s))-1
        assert self.z[i]<s<self.z[i+1]
        y=self.y[i];v=self.slopes[i];a=s-self.z[i]
        obs=(y*y+2*v*a).sqrt();dt=2*a/(y+obs)
        t=self.t[i]+dt;J=self.j[i]+dt*(y*y+y*obs+obs*obs)/3
        # At an approximate paired time the true phase error is at most epsilon*t
        # plus origin jitter times a frequency upper bound. Positive F controls its inverse.
        time_error=((eps*t+fhi*jitter)/flow).upper()
        assert t-time_error>self.t[1] and t+time_error<self.t[-2]
        lo=bisect.bisect_left(self.tflt,float(t-time_error))-1
        hi=bisect.bisect_right(self.tflt,float(t+time_error))
        slope=max(abs(v).upper() for v in self.slopes[max(0,lo):hi+1])
        actual=obs+ball(eps+slope*time_error)
        integrated=J+ball(eps*2*fhi*t+fhi*fhi*(time_error+jitter))
        return actual,integrated

def solve(file,noise,jitter,s1,s2):
    d=json.loads(Path(file).read_text());scale=d['scale'];rows=d['samples']
    g0_index=next(i for i,(u,g) in enumerate(rows) if u==d['turn_tick'])
    assert d['turn_tick']==0
    plus,minus=Leg(rows[g0_index:],scale),Leg(list(reversed(rows[:g0_index+1])),scale)
    for leg in (plus,minus):leg.tflt=list(map(float,leg.t))
    eps=F(d['uniform_error']).upper()+F(noise);jitter=F(jitter)
    ys=plus.y+minus.y;flow=min(ys)-eps;fhi=max(ys)+eps
    assert flow>0
    # For nonzero jitter the marker may lie on either adjacent phase cell.
    local=[]
    for leg in (plus,minus):
        idx=bisect.bisect_right(leg.tflt,float(jitter))
        local.extend(leg.slopes[:idx+1])
    turn_frequency=plus.y[0]+ball(eps+jitter*max(abs(x).upper() for x in local))
    P0=turn_frequency*turn_frequency
    pairs=[]
    for sx in (s1,s2):
        gp,Jp=plus.point(F(sx),eps,jitter,flow,fhi);gm,Jm=minus.point(F(sx),eps,jitter,flow,fhi)
        A=(Jp-Jm)/2;P=gp*gm
        assert A>0 and P>P0
        S=A/(P-P0)
        pairs.append((A,P,S))
    A1,P1,S1=pairs[0];A2,P2,S2=pairs[1]
    gradient=(S2-S1)/(A2-A1)
    if not gradient>0:
        print('UNRESOLVED: optical curvature insufficient at stated precision',gradient.str(7));return None
    rho=S1/gradient-A1
    if not rho>0:
        print('UNRESOLVED: inferred scaled radius not separated from zero',rho.str(7));return None
    invk2=P0+1/gradient;k=1/invk2.sqrt()
    rt=rho/invk2;M=rho/(2*gradient*invk2*invk2)
    print('relative error, trigger jitter, phases, recovered k,r,M as certified endpoints',eps.str(6),jitter.str(5),s1,s2,[(z.lower().str(12),z.upper().str(12)) for z in (k,rt,M)])
    return [[z.lower().str(25),z.upper().str(25)] for z in (k,rt,M)]

def main(file,dest):
    reports={}
    for label,noise,jit,s1,s2 in [('nominal','0','0','.85','1.43'),('error','1e-6','1e-5','.85','1.43'),('short','0','0','.4','.75')]:
        r=solve(file,noise,jit,s1,s2)
        if label in ('nominal','error'):assert r is not None
        reports[label]=r
    with (Path(dest)/'inferred.json').open('x') as f:json.dump(reports,f)
    print('PASS relative-frequency inverse using no masses, radii, emitter scale, material derivatives, or proper clock inputs')
if __name__=='__main__':main(*sys.argv[1:])
