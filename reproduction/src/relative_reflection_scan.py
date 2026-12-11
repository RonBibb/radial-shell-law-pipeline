"""Prune every unmarked candidate inner turn with specified two-sided coverage using four or more phase pairs."""
import bisect,json,sys
from pathlib import Path
from flint import arb as F,ctx
from relative_reflection_inverse import Leg,ball,one
ctx.prec=180

class Spectrum(Leg):
    def val(self,z):
        i=bisect.bisect_right(self.zflt,float(z))-1
        i=max(0,min(len(self.slopes)-1,i))
        # At a cell boundary either interpolation evaluates to the common value.
        if z<self.z[i] or z>self.z[i+1]:
            raise ValueError('phase outside selected observer-cell interval')
        y=self.y[i];a=z-self.z[i];v=self.slopes[i]
        f=(y*y+2*v*a).sqrt();dt=2*a/(y+f)
        return f,self.j[i]+dt*(y*y+y*f+f*f)/3,self.t[i]+dt
    def rangeH(self,z,r):
        f,J,t=self.val(z)
        return f+ball(self.L*r+self.heps),J
    def possible(self,z,r,ss):
        f0,J0,_=self.val(z);P0=(f0+ball(self.L*r+self.heps))**2
        A=[];S=[]
        for s in ss:
            fp,jp,_=self.val(z+s);fm,jm,_=self.val(z-s)
            fpb=fp+ball(self.L*r+self.heps);fmb=fm+ball(self.L*r+self.heps)
            p=fpb*fmb-P0
            am=(jp+jm-2*J0)/2
            da=abs((fp+fm-2*f0)/2)*r+self.L*r*r+self.heps*s
            av=am+ball(da)
            if p<0 or av<0:return False
            if not (p>0 and av>0):continue
            A.append(av);S.append(av/p)
        slopes=None
        for i in range(len(A)):
            for j in range(i+1,len(A)):
                if A[j]<=A[i]:return False
                if not A[j]>A[i]:continue
                v=(S[j]-S[i])/(A[j]-A[i])
                if v<0:return False
                if slopes is not None:
                    if not slopes.overlaps(v):return False
                    slopes=slopes.intersection(v)
                else:slopes=v
        if slopes is None:return True
        intercept=None
        for a,s in zip(A,S):
            v=s-slopes*a
            if v<0:return False
            if intercept is not None:
                if not intercept.overlaps(v):return False
                intercept=intercept.intersection(v)
            else:intercept=v
        return True

def run(file,out,extent,width):
    d=json.loads(Path(file).read_text());s=Spectrum(d['samples'],d['scale'])
    eps=F(d['uniform_error']).upper();flo=min(s.y)-eps;fhi=max(s.y)+eps
    s.L=max(abs(v).upper() for v in s.slopes)/min(s.y)
    # Pull the true data to the measured cumulative-frequency coordinate.
    dz=eps*s.t[-1];s.heps=eps+s.L*dz
    span=F(extent);ss=[span*F(j)/16 for j in (6,8,10,12,14,16)]
    # Both true +/-span phases must lie inside the measured record. We extend
    # our upper endpoint to include the possible true integrated record length.
    # For the very thin endpoint straddles omit unavailable pairs conservatively.
    zl=span;zu=s.z[-1]+dz-span;todo=[(zl.lower(),zu.upper())];kept=[];count=0
    while todo:
        l,h=todo.pop();count+=1;z=(l+h)/2;r=(h-l)/2
        tested=[q for q in ss if z-q>F(0) and z+q<s.z[-1]]
        if not s.possible(z,r,tested):continue
        if h-l<F(width):
            kept.append((l,h));continue
        todo.extend(((z,h),(l,z)))
    assert kept
    kept.sort(key=lambda p:float(p[0]));intervals=[]
    for a,b in kept:
        if intervals and not a>intervals[-1][1]:
            intervals[-1]=(intervals[-1][0],max(b,intervals[-1][1]))
        else:intervals.append((a,b))
    results=[]
    for a,b in intervals:
        t1=s.val(a)[2]-dz/flo;t2=s.val(b)[2]+dz/flo
        results.append([t1.lower().str(22),t2.upper().str(22)])
    with (Path(out)/'turn_intervals.json').open('x') as f:json.dump(results,f)
    ta=s.val(zl)[2]-dz/flo;tb=s.val(zu)[2]+dz/flo
    print('paired extent, input U range, visited boxes, retained boxes, disjoint enclosing intervals, bounded turn U',
          extent,ta.str(10),tb.str(10),count,len(kept),len(results),results[:8])
    print('PASS global necessary-condition scan for unmarked turns with declared common phase coverage')
if __name__=='__main__':run(*sys.argv[1:])
