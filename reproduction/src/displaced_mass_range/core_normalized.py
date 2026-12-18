"""Validated turn and time on the inner continuation, with E divided by mass gap."""
from displaced_clock_cover import (arb,arb_series,square,inner,M,mass,normalized,dtime,one)
from missed_join_finite import core_time,outer_constraints
from missed_join_witness import w0
_,s0=outer_constraints(mass,[arb(0)]*4)
TIME=core_time(mass,s0,w0,arb('.712').union(arb('.715')))[0]
def core(g,h,w,timed):
 rho=normalized(2,g)[0];u0=inner*inner*h
 a=rho-h+u0/(2*square(w));c=u0*square(w)/2
 def E(r):return a*square(r)+c/square(r)
 def B(r):
  e=E(r);return 1/e-g*e/(2*r)
 def Q(r):return square(B(r))-1+2*M/r
 left,right=arb('.661'),arb('.732');assert Q(left)<0<Q(right)
 for _ in range(14):
  u=(2*left+right)/3;v=(left+2*right)/3
  if Q(u)<0:left=u
  if Q(v)>0:right=v
 assert right<w and left>2*M
 t=left.union(right)
 if timed:
  for _ in range(6):
   d=Q(arb_series([t,1],prec=2))[1];assert d>0
   t=t.intersection(t.mid()-Q(t.mid())/d)
  def inside(u):
   r=t+(w-t)*square(u);e,et=E(r),E(t)
   ediv=(r+t)*(a-c/(square(r)*square(t)))
   bd=-ediv/(e*et)-g*(t*ediv-et)/(2*r*t)
   qd=(B(r)+B(t))*bd-2*M/(r*t)
   return 2*(w-t).sqrt()*B(r)/((1-2*M/r)*qd.sqrt())
  def outside(u):
   r=w+(inner-w)*u
   e=(rho-h)*square(r)+u0;bo=1/e-g*e/(2*r);f=1-2*M/r
   return (inner-w)*bo/(f*(square(bo)-f).sqrt())
  return dtime(inside,40,6)+dtime(outside,24,6)
 # This really checks the full continuum of inner switch positions, including
 # values at which time is not being evaluated. Select the outermost reachable root.
 def cover(a,b,test,n=48):
  for k in range(n):
   u=(arb(k)/n).union(arb(k+1)/n)
   if not test(a+(b-a)*u):
    if n>=320:raise ValueError('unresolved branch')
    cover(a+(b-a)*(arb(k)/n),a+(b-a)*(arb(k+1)/n),test,320)
 cut=right+arb('.012');assert cut<w
 def turning(r):return E(r)>0 and B(r)>0 and Q(arb_series([r,1],prec=2))[1]>0
 def regular(r):return E(r)>0 and B(r)>0 and Q(r)>0
 def soft(r):
  e=(rho-h)*square(r)+u0;bo=1/e-g*e/(2*r)
  return e>0 and bo>0 and square(bo)>1-2*M/r
 cover(left,cut,turning);cover(cut,w,regular);cover(w,inner,soft)
 return t
