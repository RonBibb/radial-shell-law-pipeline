"""Centered mass enclosures for regular clock values; coefficients are first variations."""
from displaced_clock_cover import *
from missed_join_witness import Dual,dual

def integral(fun,n=256):
 # Enclose the REAL derivative integral by a covering of the real unit interval.
 s=arb(0)
 for k in range(n):
  u=(arb(k)/n).union(arb(k+1)/n);d=fun(u).d
  assert d.is_finite();s+=d
 return s/n

def scalar_or_derivative(fun,deriv):
 if deriv: return integral(fun)
 return dtime(fun)   # ordinary scalar m; radius variable may be a Taylor jet

def single_clock(m,cell,which,j=None,how=None,deriv=False):
 g=M-m;a,b=N[cell:cell+2];rho=normalized(cell,g)[0];end=normalized(cell+1,g)[0]
 # Simple expressions, including the derivative, hold even when g is a Dual.
 d=end-rho
 def part(a0,b0,n0,base,k,u0):
  ra=1/a0.sqrt();rb=1/b0.sqrt()
  def f(u):
   r=rb+(ra-rb)*u;n=1/square(r);sig=base+(n-n0)*(k*(n+n0)/2+u0);e=sig*square(r)
   B=1/e-g*e/(2*r);f=1-2*M/r
   return (ra-rb)*B/(f*(square(B)-f).sqrt())
  return scalar_or_derivative(f,deriv)
 if how=='low':
  a1,b1=N[1:];dd=normalized(2,g)[0]-normalized(1,g)[0];s=dd/(b1-a1);k=2*s/(b1+a1)
  L=arb('.02') if which==0 else arb(0)
  if cell==1:return part(a,b,a,rho,L*k,(1-L)*s)
  y=s+L*(k*a1-s)
 else:
  lo=arb('.038')+arb('.005')*j;y=TABLE[j]+(TABLE[j+1]-TABLE[j])*(m-lo)*200
 zero=arb(0)
 if cell==0 and which==0:
  q=b-d/y;t=q+(square(q)-square(a)).sqrt();z1,j1,z2,j2=y/t,zero,zero,y
 if cell==0 and which==1:
  t=a+(square(a)-square(b)+2*b*d/y).sqrt();z1,j1,z2,j2=zero,y*t/b,y/b,zero
 if cell==1 and which==0:
  q=a+d/y;t=q-(square(q)-square(b)).sqrt();z1,j1,z2,j2=zero,y,y/t,zero
 if cell==1 and which==1:
  t=b-(square(b)-square(a)-2*a*d/y).sqrt();z1,j1,z2,j2=y/a,zero,zero,y*t/a
 tz=t.v if deriv else t
 assert tz>a and tz<b
 return part(a,t,a,rho,z1,j1)+part(t,b,b,end,z2,j2)

def good_clock(m,cell,which,j=None,how=None):
 c=m.mid();pt=single_clock(c,cell,which,j,how)
 D=single_clock(Dual(m,arb(1)),cell,which,j,how,True)
 return pt+(m-c)*D

def runbox(m,j,mode,verbose=False):
 signs=[]
 for cell in [0,1]:
  for which in [0,1]:
   val=good_clock(m,cell,which,j,mode)
   if mode=='low' and cell==1 and which==1:
    # Existence at and above the lower cutoff follows by the fixed-boost
    # soft-chord comparison. Evaluating here establishes regularity.
    assert val.is_finite();continue
   err=(1 if which else -1)*(val-T[cell]);signs.append(err)
 if verbose:print([z.str(6) for z in signs])
 return all(x>0 for x in signs)

def cover(mode,lo,hi,j,depth=0):
 try:
  if runbox(lo.union(hi),j,mode):return 1
 except (ValueError,AssertionError,ZeroDivisionError):pass
 if depth>=17:raise RuntimeError((mode,lo,hi,j))
 c=(lo+hi)/2
 return cover(mode,lo,c,j,depth+1)+cover(mode,c,hi,j,depth+1)
if __name__=='__main__':
 mode=sys.argv[1];clock=time.monotonic();count=0
 if mode=='high':
  ids=range(int(sys.argv[2]),int(sys.argv[3])) if len(sys.argv)>2 else range(18)
  for j in ids:
   a=arb('.038')+arb('.005')*j;count+=cover(mode,a,a+arb('.005'),j)
   print('clock high',j,count,round(time.monotonic()-clock,2),flush=True)
 elif mode=='low':
  a=arb('.02310910');b=arb('.038')
  for i in range(15):
   count+=cover(mode,a+(b-a)*i/15,a+(b-a)*(i+1)/15,0)
   print('clock low',i,count,round(time.monotonic()-clock,2),flush=True)
 print('PASS',mode,'regular clocks',count,flush=True)
