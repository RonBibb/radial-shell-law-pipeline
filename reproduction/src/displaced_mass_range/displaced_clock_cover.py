"""Certify regular intermark clock brackets for each mass in the off-join record.

For m just above its minimum, blend the two unrestricted inner endpoint chords.
Farther above, fix a shared material slope and use two one-switch profiles per
cell. All choices below are witnesses; exclusion at the sharp lower and upper
endpoints is separate. Densities and enthalpies are divided by M-m internally.
"""
from flint import arb,arb_series,ctx
from missed_join_finite import outer_constraints,mass,M,inner,mid,outer
from missed_join_witness import original_state,square,coeff
import sys,time
one=arb(1);radii=[outer,mid,inner];N=[1/(r*r) for r in radii]
boosts=[original_state(r)[0] for r in radii]
V,_=outer_constraints(mass,[arb(0)]*4);T=[V[3],V[2]]
TABLE=list(map(arb,'1.42655559358 1.43432753367 1.44229816671 1.45013213094 1.45814390254 1.46633087974 1.47469286538 1.48323122476 1.49194842514 1.50084776787 1.50993322605 1.51920934367 1.52868117271 1.53835423473 1.54823449905 1.55832837247 1.56864269757 1.57918475727 1.58996228439'.split()))
def normalized(i,g):
 r=radii[i];bo=boosts[i];D=(bo*bo+2*g/r).sqrt()
 return 2/(r*r*(D+bo)),-2/(r*r*r*D*square(D+bo))
def density_increment(i,g):
 u=g.mid();da=normalized(i,u)[0];db=normalized(i+1,u)[0]
 return db-da+(g-u)*(normalized(i+1,g)[1]-normalized(i,g)[1])
def dtime(fn,panels=48,order=6):
 step=one/panels;ret=arb(0)
 for j in range(panels):
  c=(j+arb('.5'))*step
  pt=fn(arb_series([c,1],prec=order+1))
  box=fn(arb_series([c+arb(0,(step/2).upper()),1],prec=order+1))
  val=sum(coeff(pt,k)*(step/2)**k/(k+1) for k in range(0,order,2))
  er=abs(coeff(box,order))*(step/2)**order/(order+1)
  assert val.is_finite() and er.is_finite();ret+=step*(val+arb(0,er.upper()))
 return ret
def clockpiece(g,a,b,n0,s0,k,j):
 # Density = s0 + integral from n0 of (k*n+j). Integrate in R on this smooth cell.
 ra=1/a.sqrt();rb=1/b.sqrt()
 def fun(u):
  r=rb+(ra-rb)*u;n=1/square(r);d=n-n0;sigma=s0+d*(k*(n+n0)/2+j);e=sigma*square(r)
  B=1/e-g*e/(2*r);f=1-2*M/r
  return (ra-rb)*B/(f*(square(B)-f).sqrt())
 return dtime(fun)
def profiles(i,g,y):
 a,b=N[i:i+2];rho=normalized(i,g)[0];end=normalized(i+1,g)[0];d=density_increment(i,g)
 if i==0:
  q=b-d/y;t=q+(square(q)-square(a)).sqrt();k=one/t*y
  v=a+(square(a)-square(b)+2*b*d/y).sqrt()
  parts=[(t,k,arb(0),arb(0),y),(v,arb(0),y*v/b,y/b,arb(0))]
 else:
  q=a+d/y;t=q-(square(q)-square(b)).sqrt();v=b-(square(b)-square(a)-2*a*d/y).sqrt()
  parts=[(t,arb(0),y,y/t,arb(0)),(v,y/a,arb(0),arb(0),y*v/a)]
 times=[];slopeend=[];slopefirst=[]
 for z,k,j,l,v in parts:
  assert a<z<b and y>0,(i,'switch interior',z,a,b)
  times.append(clockpiece(g,a,z,a,rho,k,j)+clockpiece(g,z,b,b,end,l,v))
  slopeend.append(l*b+v);slopefirst.append(k*a+j)
 return times,slopeend,slopefirst

def low(m,verbose=False):
 g=M-m;a,b=N[1:];rho=normalized(1,g)[0];d=density_increment(1,g);s=d/(b-a);k=2*s/(a+b)
 L=arb('.02');hardtime=clockpiece(g,a,b,a,rho,L*k,(1-L)*s)
 assert hardtime<T[1],('mixed chord time',hardtime-T[1])
 # At the lower root the soft chord is exact; increasing m makes its time
 # strictly larger by the frozen-boost G0 comparison as long as it traverses.
 softtime=clockpiece(g,a,b,a,rho,arb(0),s)
 assert softtime.is_finite()
 l=arb(0).union(L);y=s+l*(k*a-s);h=b*(s+l*(k*b-s))
 ts,_,h_outer=profiles(0,g,y)
 assert ts[0]<T[0]<ts[1],('outer times',ts[0]-T[0],ts[1]-T[0]);
 return h

def high(m,j,verbose=False):
 g=M-m;lo=arb('.038')+arb('.005')*j
 y=TABLE[j]+(TABLE[j+1]-TABLE[j])*(m-lo)*200
 tt,h_outer,sl0=profiles(0,g,y);ti,sl1,_=profiles(1,g,y)
 delta=[T[0]-tt[0],tt[1]-T[0],T[1]-ti[0],ti[1]-T[1]]
 if verbose:print([v.str(8) for v in delta])
 assert all(v>0 for v in delta),('mixed clock signs',delta)
 return N[2]*sl1[0].union(sl1[1])

def all_clocks(mode,i,lo,hi,j=-1,depth=0):
 m=lo.union(hi)
 try:
  h=low(m) if mode=='low' else high(m,j)
  assert h>0;return 1
 except (ValueError,ZeroDivisionError,AssertionError) as e:
  if depth>=18:raise RuntimeError((mode,i,lo,hi,e))
  mid=(lo+hi)/2
  return all_clocks(mode,i,lo,mid,j,depth+1)+all_clocks(mode,i,mid,hi,j,depth+1)
if __name__=='__main__':
 mode=sys.argv[1];start=time.monotonic();total=0
 if mode=='high':
  for j in range(18):
   a=arb('.038')+arb('.005')*j;b=a+arb('.005')
   total+=all_clocks(mode,j,a,b,j);print('high clock band',j,'total leaves',total,'seconds',round(time.monotonic()-start,2),flush=True)
 elif mode=='low':
  a=arb('.02310910');b=arb('.038')
  for i in range(15):
   total+=all_clocks(mode,i,a+(b-a)*i/15,a+(b-a)*(i+1)/15);print('low clock band',i,'total leaves',total,'seconds',round(time.monotonic()-start,2),flush=True)
 print('PASS',mode,'intermark clocks',total)
