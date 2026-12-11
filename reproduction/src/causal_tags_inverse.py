"""Enclose all nonnegative inner masses compatible with two necessary causal secant inequalities at five optical events."""
from flint import arb as F,ctx
from pathlib import Path
import json,sys,itertools
ctx.prec=240
one=F(1)
def rad(v):return F(0,abs(v).upper())
def box(v):return [v.lower().str(24),v.upper().str(24)]
def join(a,b):return a.union(b)
def records(d,err):
    unit=d['unit'];e=F(d['frequency_error'])+err;t=F(d['timing_error'])+err
    vals=[]
    for tag in d['tags']:
        p=tag['pair']
        f0=F(p[0][1])/unit+rad(e);f1=F(p[1][1])/unit+rad(e)
        x=-(F(p[0][0])+F(p[1][0]))/(2*unit)+rad(t)
        C=(1+(f1-f0)**2/(4*f1*f0)).sqrt()
        vals.append((x,C,f0*f1))
    return vals
def tort(m,r1,r2):
    return r2-r1+2*m*((r2-2*m)/(r1-2*m)).log()
def radius_geometry(d,data,rerr):
    R=[F(z['R'])+rad(rerr) for z in d['tags']]
    # Radius and clock bounds in this equation have explicit monotone signs.
    dx=data[-1][0]-data[0][0]
    def solve(y,a,b):
        lo=F(0);hi=a*F('.499')
        assert tort(lo,a,b)<y<tort(hi,a,b)
        for _ in range(100):
            mid=(lo+hi)/2;v=tort(mid,a,b)
            if v<y:lo=mid
            elif v>y:hi=mid
            else:break
        return lo.union(hi)
    M=join(solve(dx.lower(),R[0].lower(),R[-1].upper()),solve(dx.upper(),R[0].upper(),R[-1].lower()))
    return M,R,None
def K(h,a,b):
    return h*(b-a)/((h-b)*(h-a))+(b*(h-a)/(a*(h-b))).log()
def optical_geometry(d,data,rerr):
    X=[z[0] for z in data];P=[z[2] for z in data]
    j=len(X)//2;ratio=(X[-1]-X[j])/(X[j]-X[0])
    # Independent bounds for numerator/denominator are conservative; intervals have fixed positive endpoints.
    def ratio_at(h):
        return K(h,P[j],P[-1])/K(h,P[0],P[j])
    l0=P[-1].upper()*F('1.001');r0=l0*4
    while not ratio_at(r0)<ratio:r0*=2
    assert ratio_at(l0)>ratio
    # Monotonicity for each exact input. Two threshold searches retain the union
    # even if one comparison becomes inconclusive well before rounding precision.
    def frontier(lower):
        lo,hi=l0,r0
        for _ in range(100):
            mid=(lo+hi)/2;r=ratio_at(mid)
            if (r>ratio if lower else not r<ratio):lo=mid
            else:hi=mid
        return lo if lower else hi
    h=join(frontier(True),frontier(False))
    M=(X[-1]-X[0])/(2*K(h,P[0],P[-1]))
    return M,[2*M*h/(h-p) for p in P],h.sqrt()
def coeff_coords(R):
    n=[1/r**2 for r in R]
    n2=[y*y for y in n]
    # rows are in increasing radius, so these interpolation weights lie in (0,1).
    constraints=[]
    for i,j,k in itertools.combinations(range(len(R)),3):
        for sign,y in ((1,n),(-1,n2)):
            w=(y[j]-y[i])/(y[k]-y[i])
            constraints.append((i,j,k,w,sign))
    return n,constraints

class Admissible:
    def __init__(self,R,B):
        self.R=R;self.B=B;self.n,self.tests=coeff_coords(R)
    def Y(self,delta):
        return [2*n/(b+(b*b+2*delta/r).sqrt()) for n,r,b in zip(self.n,self.R,self.B)]
    def retained(self,lo,hi):
        span=lo.union(hi);mid=span.mid()
        r=self.R;b=self.B
        Y=self.Y(mid);D=[(bb**2+2*span/rr).sqrt() for rr,bb in zip(r,b)]
        der=[-2*n/(rr*d*(bb+d)**2) for n,rr,d,bb in zip(self.n,r,D,b)]
        for i,j,k,w,sign in self.tests:
            def test(y):return sign*((y[j]-y[i])-w*(y[k]-y[i]))
            g=test(Y)+test(der)*rad(span.rad())
            if g>0:return False
        return True
    def cover(self,maxgap,tol):
        stack=[(F(0),maxgap.upper())];ok=[];nc=0
        while stack:
            lo,hi=stack.pop();nc+=1
            if not self.retained(lo,hi):continue
            if hi-lo<tol:ok.append((lo,hi));continue
            mid=(lo+hi)/2
            stack.extend(((lo,mid),(mid,hi)))
        assert ok
        return min(a for a,b in ok).union(max(b for a,b in ok)),nc
def intersect(a,b):
    if not a.overlaps(b):raise ValueError((a,b))
    return a.intersection(b)
def interior(R,B,delta,tag):
    obs=Admissible(R,B);n=obs.n;Y=obs.Y(delta)
    z=1/tag**2
    lower=F(0);upper=max(x.upper() for x in Y)
    for i,k in itertools.combinations(range(len(R)),2):
        inside=n[i]>z>n[k]
        for y,zz,typ in ((n,z,1),([a*a for a in n],z*z,-1)):
            w=(zz-y[i])/(y[k]-y[i])
            # Centering a chord helps for nearby endpoints and permits interval-valued geometry.
            val=Y[i]+w*(Y[k]-Y[i])
            if inside==(typ==1):upper=min(upper,val.upper())
            else:lower=max(lower,val.lower())
    assert lower<=upper
    value=lower.union(upper)
    slo=F(0);shi=F('1e5')
    for y,yy in zip(n,Y):
        assert y>z or y<z
        s=(value-yy)/(z-y);t=2*z*(value-yy)/(z*z-y*y)
        if y<z:slo=max(slo,s.lower());shi=min(shi,t.upper())
        else:shi=min(shi,s.upper());slo=max(slo,t.lower())
    assert slo<=shi
    return [delta*value,delta*(z*slo.union(shi)-value)]
def run(file,dest):
    d=json.loads(Path(file).read_text());out={}
    optical='R' not in d['tags'][0]
    regimes=[('nominal','0','0'),('optical_noise','1e-10','0'),('optical_coarse','1e-8','0')] if optical else [('nominal','0','0'),('noise','1e-7','1e-7')]
    for label,e,rerr in regimes:
        data=records(d,F(e))
        M,R,H=(optical_geometry if optical else radius_geometry)(d,data,F(rerr))
        B=[a[1]*(1-2*M/r).sqrt() for a,r in zip(data,R)]
        # The unanchored search covers 0 < Δ = M-m ≤ M. Normalization also tests the limiting zero jump.
        delta,cells=Admissible(R,B).cover(M,F('.000001' if label=='nominal' else '.00001'))
        print('case, M, Δ, m width, cover boxes',label,box(M),box(delta),float(2*(M-delta).rad()),cells)
        states=[]
        for tag in (F('.85'),F('.905')):
            vals=interior(R,B,delta,tag)
            states.append([box(a) for a in vals])
        out[label]={'M':box(M),'m':box(M-delta),'gap':box(delta),'interior':states,
                    'carrier':box(H) if H is not None else None,'R':[box(z) for z in R]}
        if label=='nominal' and not optical:
            # Only necessary ranges for these reduced data; feasibility proved separately on one true plateau.
            for name,subset in [('soft',slice(0,3)),('stiff',slice(2,5))]:
                z,n=Admissible(R[subset],B[subset]).cover(M,F('.0003'))
                print('retained outer mass-gap range using only',name,box(z),n)
    with (Path(dest)/'inferred.json').open('x') as f:json.dump(out,f)
    print('PASS geometric calibration and causal-only gap bounds, no density or launch stress supplied')
if __name__=='__main__':run(*sys.argv[1:])
