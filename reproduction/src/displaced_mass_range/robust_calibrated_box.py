"""Uniform face signs for smooth causal competitors at two fixed interior masses.

The target varies in six calibrated coordinates at fixed radii, exterior,
carrier and epoch. No arbitrary twelve-dimensional raw-reading box is asserted.
Boost proxy intervals span twice the prescribed target perturbation. Smoothing
and the six-dimensional Poincare–Miranda step are given in the proof text.
"""
from core_centered import core,time_centered,TIME,guess,inner_h
from positive_pressure_cover import physics,outside_mixture
from clock_centered import single_clock
from displaced_clock_cover import boosts,arb,M,T,N,inner,normalized,density_increment,square
import sys,time
original_boosts=tuple(boosts)
def clock_faces(m,j,eps):
 g=M-m
 # Checked on 3 independent boost proxy intervals. The 3 half-durations are
 # independently allowed to vary by eps; each intermark clock varies by 2 eps.
 rapid=outside_mixture(m,j,'high',False)
 slow=single_clock(m,0,1,j,'high',False)
 fast_inner=single_clock(m,1,0,j,'high',False)
 slow_inner=single_clock(m,1,1,j,'high',False)
 margins=[T[0]-rapid,slow-T[0],T[1]-fast_inner,slow_inner-T[1]]
 assert min(v.lower() for v in margins)>2*eps, [v.str(5) for v in margins]
 physics(m,j,'high')
 # In this construction both outer and inner interpolants are convex mixtures
 # of two regular energies. Causality and matching pressure are preserved.
 return min(v.lower() for v in margins)

def inner_faces(m,h,eps,record,depth=0):
 g=M-m;w=guess(m,h);guard=arb('.004');l,r=w-guard,w+guard
 try:
  assert r<inner
  v=time_centered(g,h,l)-TIME;u=TIME-time_centered(g,h,r)
  assert v>eps and u>eps
  # Check a simple, continuous outermost turn at *every* position between
  # the moving switch faces for all proxies and enthalpy values in this tile.
  for k in range(32):
   a=l+(2*guard)*arb(k)/32;b=l+(2*guard)*arb(k+1)/32
   core(g,h,a.union(b),False)
  record.append(min(v.lower(),u.lower()))
 except (ValueError,ZeroDivisionError,AssertionError):
  if depth>=10:raise
  a,b=h.lower(),h.upper();c=(a+b)/2
  inner_faces(m,a.union(c),eps,record,depth+1);inner_faces(m,c.union(b),eps,record,depth+1)

def run(m,j,eps,clocks_only=False):
 boosts[:]=[v+arb(0,(2*eps).upper()) for v in original_boosts]
 try:
  margin=clock_faces(m,j,eps);print('mass, target radius, intermark margin',m.str(5),eps.str(4),margin.str(6),flush=True)
  if clocks_only:return
  h=inner_h(m,j);a,b=h.lower(),h.upper();count=80;mins=[]
  for k in range(count):
   sub=(a+(b-a)*arb(k)/count).union(a+(b-a)*arb(k+1)/count)
   inner_faces(m,sub,eps,mins)
  print('mass, enclosed return boxes, minimum first-mark margin',m.str(5),len(mins),min(mins).str(6),flush=True)
 finally:boosts[:]=original_boosts
if __name__=='__main__':
 e=arb(sys.argv[1]);clockonly=len(sys.argv)>2 and sys.argv[2]=='clocks'
 for m,j in [(arb('.04'),0),(arb('.12'),16)]:run(m,j,e,clockonly)
 print('PASS', 'intermark only' if clockonly else 'all calibrated observation face signs')
