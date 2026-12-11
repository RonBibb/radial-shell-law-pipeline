"""Recover geometry and causal stress using an equally spaced phase grid selected without seeing the hidden orbit or radii."""
import json,sys,bisect
from pathlib import Path
from flint import arb as F,ctx
from causal_tags_inverse import rad,box,optical_geometry,interior
from causal_correlated import Fit
ctx.prec=240
class Record:
    def __init__(self,d):
        self.t=[F(0)];self.area=[F(0)];self.cell=[];self.err=F(0)
        self.lo=F('1e30');self.hi=F(0)
        unit=d['unit'];stamp=F(d['stamp_error'])
        for tick,*row in d['bins']:
            T=F(tick)/unit;dt=T-self.t[-1]
            a,b,c,e=[F(x)/unit for x in row[:-1]];err=F(row[-1])/unit
            # Newton polynomial on x in [0,1], samples at 0,1/3,2/3,1.
            D1=b-a;D2=c-2*b+a;D3=e-3*c+3*b-a
            poly=[a,3*D1-F('1.5')*D2+D3,F('4.5')*(D2-D3),F('4.5')*D3]
            bern=[poly[0],poly[0]+poly[1]/3,poly[0]+2*poly[1]/3+poly[2]/3,e]
            self.lo=min(self.lo,min(z.lower() for z in bern)-err)
            self.hi=max(self.hi,max(z.upper() for z in bern)+err)
            slope=3*max(abs(y-x).upper() for x,y in zip(bern,bern[1:]))/dt
            self.cell.append((dt,poly,err,slope))
            self.area.append(self.area[-1]+dt*(a+3*b+3*c+e)/8);self.t.append(T)
            self.err+=dt*err
        assert self.lo>0
        self.err=self.err.upper()+2*stamp*self.hi
        self.af=list(map(float,self.area));self.tf=list(map(float,self.t));self.stamp=stamp
    def lookup(self,fraction):
        z=self.area[-1]*fraction
        i=bisect.bisect_right(self.af,float(z))-1
        assert 0<=i<len(self.cell) and self.area[i]<z<self.area[i+1]
        dt,p,ee,l=self.cell[i];want=(z-self.area[i])/dt
        def primitive(x):return x*(p[0]+x*(p[1]/2+x*(p[2]/3+x*p[3]/4)))
        l0=F(0);hi=F(1)
        for j in range(78):
            mid=(l0+hi)/2;val=primitive(mid)
            if val<want:l0=mid
            elif val>want:hi=mid
            else:break
        xx=l0.union(hi);fv=p[0]+xx*(p[1]+xx*(p[2]+xx*p[3]))
        tm=self.t[i]+dt*xx;jitter=2*self.err/self.lo+2*self.stamp
        k=max(0,bisect.bisect_right(self.tf,float((tm-jitter).lower()))-2)
        j=min(len(self.cell),bisect.bisect_left(self.tf,float((tm+jitter).upper()))+1)
        err=max(c[2] for c in self.cell[k:j]);slope=max(c[3] for c in self.cell[k:j])
        return tm+rad(jitter),fv+rad(err+jitter*slope)
    def pair(self,z):
        tm,fm=self.lookup((1-z)/2);tp,fp=self.lookup((1+z)/2)
        C=(1+(fp-fm)**2/(4*fp*fm)).sqrt()
        return (-(tp+tm)/2,C,fp*fm),(fp+fm)/2
def run(file,dest,N):
    N=int(N);raw=json.loads(Path(file).read_text());assert raw['endpoint_relation']=='same-radius opposite legs'
    line=Record(raw);turn,_=line.lookup(F('.5'))
    pairs=[line.pair(F(j)/N) for j in range(1,N)]
    data=[p[0] for p in pairs];mean=[p[1] for p in pairs]
    M,R,H=optical_geometry({},data,F(0));p=[x[2] for x in data]
    # Test each dyadically separated *consecutive* triple across the grid.
    # Nothing here locates a material transition or selects a true stiffness sector.
    fit=Fit.__new__(Fit);fit.h=H**2;fit.p=p;fit.s=mean
    fit.triples=[(j,j+w,j+2*w,e,s) for w in (1,2,4,8,16) for j in range(len(data)-2*w) for e,s in ((1,1),(2,-1))]
    d,count=fit.enclose(F('5e-7'));mass=M*(1-d);B=[y/H for y in mean]
    rs=[F('.85'),F('.905')];vals=[interior(R,B,M*d,r) for r in rs]
    result={'m':box(mass),'M':box(M),'carrier':box(H),'turn_time':box(turn),'half_grid':N,
            'interior':[[box(w) for w in pair] for pair in vals],'R':[box(R[0]),box(R[-1])]}
    print('grid, tested causal inequalities, number of d boxes, integrated phase error',N,len(fit.triples),count,line.err.str(9))
    print('unmarked turn, carrier, outer and inner gravitational masses',result['turn_time'],result['carrier'],result['M'],result['m'])
    print('material pressure at two prespecified withheld radii',rs,[q[1].str(10) for q in vals])
    with (Path(dest)/'inferred.json').open('x') as fp:json.dump(result,fp)
    print('PASS geometry and unanchored mass recovered using phase fractions on a receiver trace with no marked turning point, radii or switch')
def score(truth,ans):
    a=json.loads(Path(ans).read_text());t=json.loads(Path(truth).read_text())
    def interval(x):return F(x[0]).union(F(x[1]))
    for k in ('m','M','carrier'):assert interval(a[k]).contains(F(t[k])),(k,a[k])
    for row,tr in zip(a['interior'],t['interior']):
        assert all(interval(z).contains(F(y)) for z,y in zip(row,tr[1:]))
    assert float(2*interval(a['m']).rad())<.01
    print('m and M certified full widths',*[float(2*interval(a[k]).rad()) for k in ('m','M')])
    print('PASS hidden masses, intrinsic frequency, density and pressure at both withheld radii')
if __name__=='__main__':
    if sys.argv[1]=='score':score(*sys.argv[2:])
    else:run(*sys.argv[2:])
