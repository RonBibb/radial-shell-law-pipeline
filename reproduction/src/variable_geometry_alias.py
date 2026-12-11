"""Certify an exact same-spectrum alternative at every radius when chemistry is reversible but unknown."""
from flint import arb as F,arb_series as T,ctx
from pathlib import Path
import json,sys
from variable_geometry_probe import geometry
from causal_tags_forward import M,m,one,B,state
ctx.prec=240;ctx.cap=4
def reference(r,k):
    j=T([r,one],prec=3);f=1-2*M/j;bb=B(j,k);l=bb.log()-f.log()/2
    return bb[0]/f[0].sqrt(),f[0]*l[1],2*f[0]**2*l[2]+f[0]*f[1]*l[1]
def calc(s,M1,m1,ref):
    C,L,LL=ref;f=1-2*M1/s;B=C*f.sqrt();D=(B**2+2*(M1-m1)/s).sqrt()
    A=C/f.sqrt()*(1+2*s*L)
    AR=C/f.sqrt()*((L-M1/s**2)/f*(1+2*s*L)+2*L+2*s*LL/f)
    c=(A*A*(B/D**2+1/D)+A-2*s*AR-3*D)/(4*(A+3*D))
    return c,(A/D-1)/4,B,D
def box(x):return [x.lower().str(20),x.upper().str(20)]
def run(dest,mode):
    dest=Path(dest)
    slopes={'known_b':(-1,0,F('.55')),'known_M':(0,-1,F('-.60'))}
    dM,db,dm=map(F,slopes[mode]);extent=F('.001');eta=F(0).union(extent)
    floor=F('1e8');maxc=F(0);lowerw=one;upperw=F(0);count=0;maxh=F(0)
    # Covers the whole true traced radius band; extending the inner endpoint
    # slightly below the simple turn is harmless for these constitutive and metric expressions.
    for rlo,rhi,k in [(F('.7136'),F('.84'),2),(F('.84'),F('.88'),1),(F('.88'),one,0)]:
        todo=[(rlo+(rhi-rlo)*i/96,rlo+(rhi-rlo)*(i+1)/96,extent*j/4,extent*(j+1)/4,0) for i in range(96) for j in range(4)]
        while todo:
            l,h,al,ah,depth=todo.pop();r=l.union(h);a=al.union(ah)
            ma=M+dM*a;ba=1+db*a;mi=m+dm*a
            s=geometry(l,ma.lower(),ba.lower()).union(geometry(h,ma.upper(),ba.upper()))
            f=1-2*ma/s
            # At fixed measured X, differentiate J(M,b,s)=integral_s^b dR/f.
            JM=2*((ba-2*ma)/(s-2*ma)).log()+4*ma*(1/(s-2*ma)-1/(ba-2*ma))
            sd=f*(db/(1-2*ma/ba)+dM*JM)
            cs,w,bb,dd=calc(T([s,sd],prec=2),T([ma,dM],prec=2),T([mi,dm],prec=2),reference(r,k))
            inward=cs[1] if k==1 else -cs[1]
            if inward>0 and extent*abs(inward)<1 and 0<w[0]<1 and bb[0]>0 and dd[0]>bb[0]:
                floor=min(floor,inward.lower());maxc=max(maxc,inward.upper())
                lowerw=min(lowerw,w[0].lower());upperw=max(upperw,w[0].upper())
                # H_alt/H_true = sqrt(f_ref/f_alt). Bound first derivative in λ
                # instead of subtracting nearly identical lapse factors.
                fprime=-2*dM/s+2*ma*sd/s**2
                maxh=max(maxh,(abs(fprime)/(2*f)).upper());count+=1
                continue
            if depth>=27:raise RuntimeError((r,a,inward,w[0],bb[0],dd[0]))
            if h-l>8*(ah-al) or (ah-al)<F('6e-5'):
                c=(l+h)/2;todo.extend([(l,c,al,ah,depth+1),(c,h,al,ah,depth+1)])
            else:
                c=(al+ah)/2;todo.extend([(l,h,al,c,depth+1),(l,h,c,ah,depth+1)])
    M1=M+extent*dM;mi=m+extent*dm;b=1+extent*db
    print('mode, subcells, minimum/maximum inward sound-speed derivative, pressure ratio cover and log carrier fractional drift upper',
          mode,count,floor.str(9),maxc.str(9),lowerw.str(7),upperw.str(7),(extent*maxh).str(9))
    # Optical equivalence is exact: dX=ds/f, C is unchanged, H²f is unchanged.
    vals=[]
    for r,k in [(F('.72'),2),(F('.86'),1),(F('.94'),0)]:
        s=geometry(r,M1,b);c,w,bb,dd=calc(s,M1,mi,reference(r,k));H=F('1.37')*((1-2*M/r)/(1-2*M1/s)).sqrt()
        vals.append([box(s),box(c),box(H)])
        print('true R, alternative R/c/carrier',r.str(6),s.str(12),c.str(12),H.str(12))
    assert not F(vals[0][2][0]).union(F(vals[0][2][1])).overlaps(F(vals[-1][2][0]).union(F(vals[-1][2][1])))
    with (dest/'result.json').open('x') as ff:json.dump({'M':box(M1),'m':box(mi),'b':box(b),'min_inward_derivative':str(floor),
        'max_inward_derivative':str(maxc),'log_drift_bound':str(extent*maxh),'rows':vals},ff)
    print('PASS strictly causal pressure and nonconstant reversible carrier reproduce an exactly identical full trace for every 0<lambda<=.001')
if __name__=='__main__':run(*sys.argv[1:])
