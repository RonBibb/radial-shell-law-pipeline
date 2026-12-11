"""Globally prune possible reflection centers of an unequal crop using only stable-line optics and required two-sided coverage."""
import bisect,itertools,json,sys,math
from pathlib import Path
from flint import arb as F,ctx
from full_phase_inverse import Record
from causal_tags_inverse import rad,box
ctx.prec=170
class Moments(Record):
    def __init__(self,d):
        super().__init__(d)
        self.J=[F(0)];self.square=[];self.fp=[];self.lower=float(self.lo)
        self.der=max(c[3].upper() for c in self.cell)
        for dt,p,err,dd in self.cell:
            a=[F(0)]*7
            for i in range(4):
                for j in range(4):a[i+j]+=p[i]*p[j]
            a=[v/(i+1) for i,v in enumerate(a)]
            self.square.append(a);self.J.append(self.J[-1]+dt*sum(a))
            self.fp.append([float(z) for z in p])
    def point(self,z,radius):
        ar=self.area[-1]*z;i=bisect.bisect_right(self.af,float(ar))-1
        assert 0<=i<len(self.cell)
        dt,p,eps,_=self.cell[i]
        dz=(ar-self.area[i])/dt
        a,b,c,d=self.fp[i];q=float(dz)
        x=min(1.,max(0.,q/a))
        for _ in range(4):
            y=a+x*(b+x*(c+x*d))
            residual=x*(a+x*(b/2+x*(c/3+x*d/4)))-q
            x=min(1.,max(0.,x-residual/y))
        x=F(x);t=self.t[i]+x*dt
        v=p[0]+x*(p[1]+x*(p[2]+x*p[3]))
        loc=abs(x*(p[0]+x*(p[1]/2+x*(p[2]/3+x*p[3]/4)))-dz)*dt
        terr=((2*self.err+loc+radius*self.area[-1])/self.lo+2*self.stamp).upper()
        left=max(0,bisect.bisect_right(self.tf,float((t-terr).lower()))-2)
        right=min(len(self.cell),bisect.bisect_left(self.tf,float((t+terr).upper()))+1)
        # For broad boxes a global derivative bound avoids repeated whole-record scans.
        if right-left>20:slope=self.der;error=self.maxerror
        else:slope=max(s[3] for s in self.cell[left:right]);error=max(s[2] for s in self.cell[left:right])
        j=F(0)
        for s in reversed(self.square[i]):j=j*x+s
        J=self.J[i]+dt*x*j
        return v+rad(error+terr*slope),J+rad(2*self.hi*self.err+self.hi**2*(terr+self.stamp)),t+rad(terr)
    def possible(self,mid,size):
        vals=[]
        for s in self.offsets:
            p,j,_=self.point(mid+s,size);q,k,_=self.point(mid-s,size)
            vals.append((p*q,(j+k)/2))
        for i,j,k,l in self.tests:
            pi,ai=vals[i];pj,aj=vals[j];pk,ak=vals[k];pl,al=vals[l]
            w=(pi-pj)*(pk-pl)*(ai-al)*(ak-aj)-(ai-aj)*(ak-al)*(pi-pl)*(pk-pj)
            if not w.contains(0):return False
        return True
def run(file,dest,tol):
    doc=json.loads(Path(file).read_text());rows=doc['bins'];i=len(rows)//17;j=len(rows)-len(rows)//41
    origin=rows[i-1][0]
    raw={'unit':doc['unit'],'stamp_error':doc['stamp_error'],'bins':[[r[0]-origin,*r[1:]] for r in rows[i:j]]}
    m=Moments(raw);m.maxerror=max(c[2] for c in m.cell)
    m.offsets=list(map(F,('0','.055','.12','.175','.235','.29')))
    m.tests=[(0,2,4,5),(0,1,3,5),(1,2,4,5),(0,1,2,4),(0,1,3,4)]
    left=F('.30');right=F('.70');todo=[(left,right)];kept=[];visited=0
    while todo:
        a,b=todo.pop();center=(a+b)/2;width=(b-a)/2;visited+=1
        if not m.possible(center,width):continue
        if (b-a)<F(tol):kept.append((a,b))
        else:todo.extend(((a,center),(center,b)))
    assert kept
    bands=[]
    for a,b in sorted(kept,key=lambda q:float(q[0])):
        if bands and not a>bands[-1][1]:bands[-1]=(bands[-1][0],b)
        else:bands.append((a,b))
    ubands=[m.point((a+b)/2,(b-a)/2)[2] for a,b in bands]
    item={'phase_fraction':[box(a.union(b)) for a,b in bands],'receiver_intervals':[box(z) for z in ubands],
          'origin':origin,'unit':doc['unit'],'minimum_two_sided_phase_fraction':'.30','visited':visited,'retained':len(kept)}
    with (Path(dest)/'centers.json').open('x') as ff:json.dump(item,ff)
    print('minimum 30% two-sided phase coverage, tested/kept boxes and observed receiver time bands',visited,len(kept),item['receiver_intervals'])
    print('PASS exhaustive necessary-condition pruning for unmarked centers within the stated coverage domain')
def score(truth,file):
    raw=json.loads(Path(file).read_text());t=json.loads(Path(truth).read_text())
    z=F(t['turn'])-F(raw['origin'])/raw['unit']
    bands=[F(row[0]).union(F(row[1])) for row in raw['receiver_intervals']]
    assert any(b.contains(z) for b in bands)
    print('true turn and total candidate-window lengths',z.str(15),[float(2*k.rad()) for k in bands])
    print('PASS withheld physical center survived global crop-only pruning')
if __name__=='__main__':
    if sys.argv[1]=='score':score(*sys.argv[2:])
    else:run(*sys.argv[2:])
