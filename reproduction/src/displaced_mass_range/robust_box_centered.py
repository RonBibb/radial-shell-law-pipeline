"""Same calibrated box, with centered first-variation bounds for the three proxy boosts."""
import robust_calibrated_box as box
from missed_join_witness import Dual
from displaced_clock_cover import arb,one,T,boosts
import sys

def centered(fn,eps):
 orig=box.original_boosts
 boosts[:]=orig
 center=fn(False)
 cloud=[v+arb(0,(2*eps).upper()) for v in orig]
 try:
  corrections=arb(0)
  for i in range(3):
   boosts[:]=[Dual(v,arb(int(i==k))) for k,v in enumerate(cloud)]
   derivative=fn(True)
   corrections+=abs(derivative).upper()*2*eps
  return center+arb(0,corrections.upper())
 finally:boosts[:]=cloud

def faces(m,j,eps):
 raw=[centered(lambda D:box.outside_mixture(m,j,'high',D),eps),
      centered(lambda D:box.single_clock(m,0,1,j,'high',D),eps),
      centered(lambda D:box.single_clock(m,1,0,j,'high',D),eps),
      centered(lambda D:box.single_clock(m,1,1,j,'high',D),eps)]
 margins=[T[0]-raw[0],raw[1]-T[0],T[1]-raw[2],raw[3]-T[1]]
 assert min(v.lower() for v in margins)>2*eps,[v.str(5) for v in margins]
 box.physics(m,j,'high')
 return min(v.lower() for v in margins)
if __name__=='__main__':
 box.clock_faces=faces;e=arb(sys.argv[1]);quiet=(len(sys.argv)>2 and sys.argv[2]=='clocks')
 for m,j in [(arb('.04'),0),(arb('.12'),16)]:box.run(m,j,e,quiet)
 print('PASS', 'intermark only' if quiet else 'full six-coordinate smooth-rival faces')
