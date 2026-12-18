"""Prove regular inner completion throughout the intermark construction's mass range."""
from core_centered import *
start=time.monotonic()
def hsplit(m,a,b,depth=0):
 h=a.union(b)
 try:
  if clock_tile(m,h,True):return 1
 except (AssertionError,ValueError,ZeroDivisionError):pass
 if depth>=3:raise ValueError('refine mass')
 c=(a+b)/2
 return hsplit(m,a,c,depth+1)+hsplit(m,c,b,depth+1)
def massbox(a,b,j,depth=0):
 m=a.union(b)
 try:
  h=inner_h(m,j)
  n=max(1,int(float((h.upper()-h.lower())/arb('.0009')))+1)
  # n is a search choice; the closed tiles cover the full directed interval.
  lo,hi=h.lower(),h.upper();step=(hi-lo)/n
  return sum(hsplit(m,lo+i*step,lo+(i+1)*step) for i in range(n))
 except (ValueError,AssertionError,ZeroDivisionError):
  if depth>=8:raise
  c=(a+b)/2;return massbox(a,c,j,depth+1)+massbox(c,b,j,depth+1)
if __name__=='__main__':
 j0,j1=map(int,sys.argv[1:3]);count=0
 for j in range(j0,j1):
  if j<0:a,b=arb('.02310910'),arb('.038');cells=90
  else:a=arb('.038')+j*arb('.005');b=a+arb('.005');cells=32
  for k in range(cells):
   count+=massbox(a+(b-a)*k/cells,a+(b-a)*(k+1)/cells,j)
   if k%8==7 or k+1==cells:print('inner continuation',j,k+1,'of',cells,'tiles',count,'seconds',round(time.monotonic()-start,2),flush=True)
 print('PASS sharp inner coverage',j0,j1,count,flush=True)
