"""Five directed, paired ray observations of a true stiff-to-soft causal shell with a physical interior reflection."""
import json,sys
from pathlib import Path
from flint import arb as F,arb_series as S,ctx
from kinetic_certificate import one,M0,m0,a0,b0,e0,u,panel_integral
delta=F('.15');M=M0+delta;m=m0+a0/b0*delta+(a0/b0-1)*delta**2/2
ctx.prec=240
switch=F('.88');last=F('.84');soft=F(0);hard=F(1)
def nextstate(n,n0,D0,h0,c):
    t=n/n0;h=h0*t**(1+c)
    return D0+(h-h0)/(1+c),h
def state(R,k):
    n=1/R**2
    D=e0;h=e0*(1+u/2)
    if k==0:return nextstate(n,one,D,h,hard)
    D,h=nextstate(1/switch**2,one,D,h,hard)
    if k==1:return nextstate(n,1/switch**2,D,h,soft)
    D,h=nextstate(1/last**2,1/switch**2,D,h,soft)
    return nextstate(n,1/last**2,D,h,1)
def B(R,k):
    D,h=state(R,k);E=R*R*D
    return (M-m)/E-E/(2*R)
def Q(R,k):return B(R,k)**2-1+2*M/R
def run(dest,slack='0',design='five'):
    global soft,hard
    soft=F(slack);hard=1-soft
    dest=Path(dest)
    hi=last
    for j in range(1,501):
        lo=last-F(j)/2000
        if Q(lo,2)<0:break
        hi=lo
    assert Q(lo,2)<0<Q(hi,2),(Q(lo,2),Q(hi,2))
    for _ in range(190):
        mid=(lo+hi)/2;q=Q(mid,2)
        if q<0:lo=mid
        elif q>0:hi=mid
        else:break
    rt=lo.union(hi);assert rt.rad()<F('1e-40') and rt>2*M
    # Propagate coordinate time only between the five marks. An additive time per leg
    # cancels in mean differences. For a physical full trace use the actual turn
    # as origin, with an enclosed critical change of variable r=rt+z^2.
    def qreg_rad(r):
        # The innermost piece has E=A R²+C/R². Factor Q(R)-Q(rt) exactly
        # as a divided difference, valid also at the simple endpoint.
        D,h=state(last,2)
        coeff_a=D-h/2;coeff_b=h*last**4/2
        Er=coeff_a*r*r+coeff_b/r**2;Et=coeff_a*rt**2+coeff_b/rt**2
        slope=(r+rt)*(coeff_a-coeff_b/(r*r*rt*rt))
        # (B(r)-B(rt))/(r-rt)
        db=-(M-m)*slope/(Er*Et)-(rt*slope-Et)/(2*r*rt)
        return (B(r,2)+B(rt,2))*db-2*M/(r*rt)
    zmax=(last-rt).sqrt()
    def clock0(z):
        r=rt+z*z
        return 2*B(r,2)/((1-2*M/r)*qreg_rad(r).sqrt())
    T=panel_integral(clock0,F(0),zmax,4096)
    assert T>0,(rt,T)
    designs={'five':('.84','.86','.88','.93','.98'),'six':('.842','.856','.872','.895','.932','.976')}
    nodes=list(map(F,designs[design]))
    s0=last;data=[];optical=[];truth=[];carrier=F('1.37')
    eps=F('2e-8');unit=10**13
    def packed(x,ee):
        k=round(float(x)*unit)
        assert abs(x-F(k)/unit)<ee,(x,ee)
        return k
    for j,R in enumerate(nodes):
        k=1 if R.mid()<=switch.mid() else 0
        ends=[switch,R] if s0<switch<R else [R]
        for r_end in ends:
            if not s0<r_end:continue
            layer=1 if r_end.mid()<=switch.mid() else 0
            def dt(r):
                return B(r,layer)/((1-2*M/r)*Q(r,layer).sqrt())
            T+=panel_integral(dt,s0,r_end,1536)
            s0=r_end
        D,h=state(R,k);f=1-2*M/R;beta=B(R,k);v=Q(R,k).sqrt()
        H=F('1.1')+F('.15')*(11*R).sin()
        x=R+2*M*(R/(2*M)-1).log()
        pairs=[[packed(s*T-x+4,eps),packed(H*(beta+s*v),eps)] for s in (-1,1)]
        data.append({'R':str(float(R)),'pair':pairs})
        direct=[[packed(s*T-x+4,F('2e-12')),packed(carrier*(beta+s*v),F('2e-12'))] for s in (-1,1)]
        optical.append({'pair':direct})
        truth.append([R.str(18),D.str(22),(h-D).str(22)])
        s0=R
    for lo,hi,k in [(rt,last,2),(last,switch,1),(switch,one,0)]:
        for j in range(256):
            r=(lo+(hi-lo)*j/256).union(lo+(hi-lo)*(j+1)/256)
            D,h=state(r,k);beta=B(r,k);E=D*r**2
            dust=(m-F('.01'))/delta-delta/(2*r)
            assert 0<h and D>0 and h<2*D and beta>0 and dust>beta+E/r
            if k==2:
                assert qreg_rad(r)>0
            else:assert Q(r,k)>0
    print('actual turn and normalized R/density/pressure at five experimental labels',rt.str(17),truth)
    with (dest/'observed.json').open('x') as f:
        json.dump({'unit':unit,'frequency_error':'2e-8','timing_error':'2e-8','tags':data},f)
    with (dest/'optical.json').open('x') as f:
        json.dump({'unit':unit,'frequency_error':'2e-12','timing_error':'2e-12','tags':optical},f)
    mid=[]
    for R,k in [(F('.85'),1),(F('.905'),0)]:
        D,h=state(R,k);mid.append([R.str(18),D.str(22),(h-D).str(22)])
    with (dest/'truth.json').open('x') as f:
        json.dump({'slack':slack,'m':m.str(30),'M':M.str(30),'rt':rt.str(30),'carrier':carrier.str(30),'tags':truth,'switch':switch.str(26),'interior':mid},f)
    print('PASS five physical paired labels, reversible unknown carrier, strict ordinary branch and first reflection')
if __name__=='__main__':run(*sys.argv[1:])
