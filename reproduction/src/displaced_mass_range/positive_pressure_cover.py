"""Restrict the outer time interpolation to positive-pressure physical materials."""
from clock_centered import *
TH=arb('.25')
def outside_mixture(m,j,mode,deriv):
 g=M-m;a,b=N[:2];s0=normalized(0,g)[0];s1=normalized(1,g)[0];d=s1-s0
 if mode=='low':
  u,v=N[1:];s=(normalized(2,g)[0]-normalized(1,g)[0])/(v-u)
  y=s+arb('.02')*(2*s*u/(u+v)-s)
 else:
  lo=arb('.038')+j*arb('.005');y=TABLE[j]+(TABLE[j+1]-TABLE[j])*(m-lo)*200
 q=b-d/y;t=q+(square(q)-square(a)).sqrt();v=a+(square(a)-square(b)+2*b*d/y).sqrt()
 t0=t.v if deriv else t;v0=v.v if deriv else v;assert a<v0<t0<b
 def piece(na,nb,idx):
  ra,rb=1/na.sqrt(),1/nb.sqrt()
  def fn(x):
   r=rb+(ra-rb)*x;n=1/square(r)
   fast=(s0+(n-a)*(n+a)*y/(2*t)) if idx<2 else (s1+(n-b)*y)
   slow=(s0+(n-a)*y*v/b) if idx==0 else (s1+(n-b)*(n+b)*y/(2*b))
   E=square(r)*(fast+TH*(slow-fast));boost=1/E-g*E/(2*r);f=1-2*M/r
   return (ra-rb)*boost/(f*(square(boost)-f).sqrt())
  return scalar_or_derivative(fn,deriv)
 return piece(a,v,0)+piece(v,t,1)+piece(t,b,2)

def physics(m,j,mode):
 g=M-m;a,b=N[:2];sig=normalized(0,g)[0];d=density_increment(0,g)
 if mode=='low':
  u,v=N[1:];s=density_increment(1,g)/(v-u);y=s+arb(0).union(arb('.02'))*(2*s*u/(u+v)-s)
 else:
  lo=arb('.038')+j*arb('.005');y=TABLE[j]+(TABLE[j+1]-TABLE[j])*(m-lo)*200
 q=b-d/y;t=q+(square(q)-square(a)).sqrt();v=a+(square(a)-square(b)+2*b*d/y).sqrt()
 pf=y*a/t;ps=y*v/b
 assert pf>0 and ps>pf
 h=a*(pf+TH*(ps-pf)).union(ps);p=h-sig
 # Continue with constant p to the common unit launch R=1; p>0 and sigma-p>0
 # there also hold throughout compression by the causal derivative bounds.
 assert p>0 and sig+h*(square(outer)-1)>p
 for k in range(48):
  r=outer+(1-outer)*(arb(k)/48).union(arb(k+1)/48)
  e=sig*square(r)+h*(square(outer)-square(r));bo=1/e-g*e/(2*r);f=1-2*M/r
  assert e>0 and bo>0 and square(bo)>f

def validate(m,j,mode):
 c=m.mid();v=outside_mixture(c,j,mode,False)+(m-c)*outside_mixture(Dual(m,one),j,mode,True)
 assert v<T[0]
 if mode=='low':
  # At minimal y, the largest slow profile is the highest outer energy used.
  # The observed time lies below that maximum, and all these profiles traverse.
  # Its regularity is also checked directly by the polynomial energy bound below.
  g=M-m;a,b=N[:2];u,vv=N[1:];s=density_increment(1,g)/(vv-u);y=s+arb('.02')*(2*s*u/(u+vv)-s)
  d=density_increment(0,g);v=a+(square(a)-square(b)+2*b*d/y).sqrt();sig0=normalized(0,g)[0];sig1=normalized(1,g)[0]
  for k in range(192):
   n=a+(b-a)*(arb(k)/192).union(arb(k+1)/192);r=1/n.sqrt();d1=sig0+(n-a)*y*v/b;d2=sig1+(n-b)*(n+b)*y/(2*b)
   rho=d1 if n<v else d2 if n>v else d1.union(d2);e=rho*square(r);bo=1/e-g*e/(2*r);assert e>0 and bo>0 and square(bo)>1-2*M/r
 physics(m,j,mode)

def coverp(a,b,j,mode,depth=0):
 try:validate(a.union(b),j,mode);return 1
 except (ValueError,AssertionError,ZeroDivisionError):
  if depth>=16:raise
  c=(a+b)/2;return coverp(a,c,j,mode,depth+1)+coverp(c,b,j,mode,depth+1)
if __name__=='__main__':
 st=time.monotonic();count=0
 for j in range(-1,18):
  if j<0:a,b=arb('.02310910'),arb('.038')
  else:a=arb('.038')+arb('.005')*j;b=a+arb('.005')
  count+=coverp(a,b,j,'low' if j<0 else 'high');print('pressure/flight band',j,count,'seconds',round(time.monotonic()-st,3),flush=True)
 print('PASS positive pressure and DEC on whole orbit and launch extension, physical outer time mixtures')
