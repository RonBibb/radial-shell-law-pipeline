"""Centered enclosures in trial mass gap and enthalpy for a regularized turn clock."""
from sharp_core_cover import *
from missed_join_witness import Dual,dual
from flint import arb_series
from displaced_clock_cover import inner

def time_centered(g,h,w,n=128):
 pt=core(g.mid(),h.mid(),w,True)
 def coeffs(g,h):
  rho=normalized(2,g)[0];u0=square(inner)*h
  return rho-h+u0/(2*square(w)),u0*square(w)/2,rho,u0
 a,c,_,_=coeffs(g,h)
 def radicand(r,g,a,c):
  e=a*square(r)+c/square(r);B=1/e-g*e/(2*r)
  return square(B)-1+2*M/r
 left,right=arb('.661'),arb('.732')
 def Q(r):return radicand(r,g,a,c)
 assert Q(left)<0<Q(right)
 for _ in range(15):
  u=(2*left+right)/3;v=(left+2*right)/3
  if Q(u)<0:left=u
  if Q(v)>0:right=v
 t=left.union(right)
 for _ in range(6):
  d=Q(arb_series([t,1],prec=2))[1];assert d>0
  t=t.intersection(t.mid()-Q(t.mid())/d)
 d=Q(arb_series([t,1],prec=2))[1];assert d>0
 def derivative(gg,hh):
  a,c,rho,u0=coeffs(gg,hh)
  tt=Dual(t,-radicand(t,gg,a,c).d/d)
  def E(r):return a*square(r)+c/square(r)
  def B(r):
   e=E(r);return 1/e-gg*e/(2*r)
  et=E(tt);bt=B(tt);pref=2*(w-tt).sqrt()
  def kin(u):
   r=tt+(w-tt)*square(u);ev=E(r);ed=(r+tt)*(a-c/(square(r)*square(tt)))
   bdiv=-ed/(ev*et)-gg*(tt*ed-et)/(2*r*tt)
   br=1/ev-gg*ev/(2*r);qd=(br+bt)*bdiv-2*M/(r*tt)
   return pref*br/((1-2*M/r)*qd.sqrt())
  def kout(u):
   r=w+(inner-w)*u;ev=(rho-hh)*square(r)+u0;bo=1/ev-gg*ev/(2*r);f=1-2*M/r
   return (inner-w)*bo/(f*(square(bo)-f).sqrt())
  s=arb(0)
  for k in range(n):
   interval=(arb(k)/n).union(arb(k+1)/n);z=kin(interval).d+kout(interval).d
   assert z.is_finite();s+=z
  return s/n
 return pt+(g-g.mid())*derivative(Dual(g,one),Dual(h,arb(0)))+(h-h.mid())*derivative(Dual(g,arb(0)),Dual(h,one))

def clock_tile(m,h,reg=False,verbose=False):
 g=M-m;w=guess(m.mid(),h.mid()).mid();guard=arb('.004')
 l,r=w-guard,w+guard;assert r<inner
 v=time_centered(g,h,l)-TIME;u=time_centered(g,h,r)-TIME
 if verbose:print('w, time residuals',float(w),v.str(5),u.str(5),flush=True)
 assert v>0>u
 if reg:
  for k in range(32):
   a=l+(r-l)*arb(k)/32;b=l+(r-l)*arb(k+1)/32;core(g,h,a.union(b),False)
 return True
if __name__=='__main__':
 m=arb(sys.argv[1]);j=int(sys.argv[2]);h=inner_h(m,j).mid()
 for rw,hw in [('.0002','.001'),('.0001','.0005'),('.00005','.0003'),('.00003','.0002')]:
  try:
   st=time.monotonic();clock_tile(m+arb(0,arb(rw).upper()),h+arb(0,arb(hw).upper()),True,True);print('passed radii',rw,hw,round(time.monotonic()-st,3),flush=True)
  except (ValueError,AssertionError) as e:print('fail',rw,hw,type(e).__name__,str(e)[:30])
