"""A uniformly timed synthetic spectrum containing the whole reflection, with no interior event labels."""
import json,sys,math
from pathlib import Path
from flint import arb as F,arb_series as S,ctx
from causal_tags_forward import M,m,e0,u,one,state,switch,last
ctx.prec=256;ctx.cap=14
def ball(x):return F(0,abs(x).upper())
def signal(r,v):return F('1.37')*((1-2*M/r+v*v).sqrt()+v)
def rhs(r,v,k):
    B=(1-2*M/r+v*v).sqrt();g=B+v;D,h=state(r,k);p=h-D;E=D*r*r
    return g*v,g*(B*(2*r*p*((M-m)/E**2+1/(2*r))+D/2)-M/r**2)
def jets(r,v,k,n):
    a=[r];b=[v]
    for j in range(n):
        f,z=rhs(S(a,prec=j+1),S(b,prec=j+1),k)
        a.append(f[j]/(j+1));b.append(z[j]/(j+1))
    return a,b
def value(cs,end,x):
    y=end
    for a in reversed(cs):y=y*x+a
    return y
def piece(r,v,k,dt):
    R=r+ball(dt);V=v+ball(2*dt);rr,rv=rhs(R,V,k)
    assert abs(rr)<1 and abs(rv)<2
    cs,vs=jets(r,v,k,8);bs,bv=jets(R,V,k,9)
    cfs=signal(S(cs,prec=9),S(vs,prec=9));bfs=signal(S(bs,prec=10),S(bv,prec=10))
    def out(h):
        return value(cs,bs[9],h),value(vs,bv[9],h)
    def frequency(h):return value([cfs[i] for i in range(9)],bfs[9],h)
    return out,frequency,abs(bfs[1]).upper(),abs(bfs[2]).upper(),abs(bfs[4]).upper(),R,V
def run(dest,n):
    dest=Path(dest);n=int(n);dt=one/n;unit=10**15
    B=(M-m)/e0-e0/2;r=one;v=-(B*B-1+2*M).sqrt()
    # Only the forward integrator uses the source material transitions.
    stops=[(switch,-1,0),(last,-1,1),(last,1,2),(switch,1,1),(one,1,0)]
    stage=0;u0=F(0);bins=[];maxerr=F(0);sumerr=F(0);tstamp=F(0);maxreg=F(0)
    while stage<len(stops):
        off=F(0);pieces=[];end=dt
        while off<dt and stage<len(stops):
            target,orient,k=stops[stage];rest=dt-off
            at,fr,first,second,fourth,R,V=piece(r,v,k,rest.upper())
            rn,vn=at(rest)
            if orient*(rn-target)>0:
                assert orient*V>0
                a,b=F(0),rest
                for i in range(86):
                    mid=(a+b)/2;z=orient*(at(mid)[0]-target)
                    if z<0:a=mid
                    elif z>0:b=mid
                    else:break
                length=a.union(b);rr,v=at(length);assert rr.contains(target)
                r=target;stage+=1
            else:
                assert orient*(rn-target)<0
                if R.overlaps(target):assert not V.contains(0)
                length=rest;r,v=rn,vn
            pieces.append((off,off+length,fr,first,second,fourth))
            if stage==len(stops):
                end=off+length;break
            if length is rest:break
            off+=length
        t1=u0+end
        tick=round(float(t1)*unit)
        jitter=abs(t1-F(tick)/unit).upper()
        assert jitter<F('2e-9'),(jitter,t1,len(bins))
        tstamp=max(tstamp,jitter)
        ys=[];rounderr=F(0)
        for j in range(4):
            x=end*j/3;fs=[fn(x-lo) for lo,hi,fn,_a,_b,_c in pieces if not(x<lo or x>hi)]
            assert fs
            y=fs[0]
            for f in fs[1:]:y=y.union(f)
            z=round(float(y)*unit);ys.append(z);rounderr=max(rounderr,abs(y-F(z)/unit).upper())
        # Lebesgue norm of the cubic equispaced four-node rule is <2. A
        # material corner preserves F and F' and has bounded piecewise F''.
        if len(pieces)==1:
            err=pieces[0][5]*end**4;maxreg=max(maxreg,err.upper())
        else:err=3*max(p[4] for p in pieces)*end**2/4
        err+=2*rounderr+5*tstamp*max(p[3] for p in pieces)
        ej=math.ceil(float(abs(err).upper())*unit)+3
        assert F(ej)/unit>=err
        bins.append([tick,*ys,ej]);maxerr=max(maxerr,F(ej)/unit);sumerr+=end*F(ej)/unit
        u0=t1
        assert len(bins)<n*25
    with (dest/'spectrum.json').open('x') as f:
        json.dump({'unit':unit,'bins':bins,'endpoint_relation':'same-radius opposite legs',
                   'stamp_error':tstamp.upper().str(18)},f,separators=(',',':'))
    print('uniform-clock cubic cells, total receiver span, largest regular and any spectral error, integrated absolute error',
          len(bins),u0.str(18),maxreg.str(10),maxerr.str(10),sumerr.str(10),'endpoint stamp uncertainty',tstamp.str(10))
    print('PASS symmetric physical excursion reported solely on the receiver clock; all interior markers withheld')
if __name__=='__main__':run(*sys.argv[1:])
