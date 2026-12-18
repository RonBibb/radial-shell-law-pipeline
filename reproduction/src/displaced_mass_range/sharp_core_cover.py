"""Verify that every intermediate-mass material can fit the turn-to-first-mark time."""
from core_normalized import core,TIME
from displaced_clock_cover import arb,one,square,M,N,normalized,density_increment,TABLE
import json,sys,time
from pathlib import Path
CF=[[arb(v) for v in row] for row in json.loads(Path(__file__).with_name('sharp_core_proposal.json').read_text(),parse_float=str)]
def cheb(a,x):
 t=one;u=x;s=a[0]*t+a[1]*u
 for v in a[2:]:t,u=u,2*x*u-t;s+=v*u
 return s
def guess(m,h):
 x=(m-arb('.023'))*2/arb('.105')-1
 y=(h-(arb('1.94')+arb('3.25')*(m-arb('.023'))))/arb('.065')
 return cheb([cheb([c[j] for c in CF],x) for j in range(3)],y)
def inner_h(m,j):
 a,b=N[1:];g=M-m;dd=density_increment(1,g);s=dd/(b-a);k=2*s/(a+b)
 if j<0:return b*(s+arb(0).union(arb('.02'))*(k*b-s))
 lo=arb('.038')+arb('.005')*j;y=TABLE[j]+(TABLE[j+1]-TABLE[j])*(m-lo)*200
 q=a+dd/y;t=q-(square(q)-square(b)).sqrt();v=b-(square(b)-square(a)-2*a*dd/y).sqrt()
 h=b*(y*b/t).union(y*v/a);assert h.is_finite() and h>0
 return h

def time_bracket(m,h,reg=True,detail=False):
 g=M-m
 # A switch need only exist separately at each (m,h); choose bracket around this box's center.
 w=guess(m.mid(),h.mid()).mid();guard=arb('.004');left=w-guard;right=w+guard
 assert right<arb('.85')
 v=core(g,h,left,True)-TIME;u=core(g,h,right,True)-TIME
 if detail:print('w, time residuals',float(w),v.str(5),u.str(5),flush=True)
 assert v>0>u
 if reg:
  # large collections of timed tiles can use previously verified regularity boxes
  # that enclose this (m,h) tile and the whole candidate w bracket.
  for k in range(32):
   z=left+(right-left)*arb(k)/32;v=left+(right-left)*arb(k+1)/32
   core(g,h,z.union(v),False)
 return True
if __name__=='__main__':
 m=arb(sys.argv[1]);j=int(sys.argv[2]);h=inner_h(m,j).mid()
 for rw in ['.0001','.00002','.000005','.000001']:
  for hw in ['.001','.0003','.0001','.00003','.00001']:
   try:
    time_bracket(m+arb(0,arb(rw).upper()),h+arb(0,arb(hw).upper()),False,True);print('passed radii',rw,hw,flush=True);break
   except (ValueError,AssertionError):pass
