"""Cover the entire mass-offset segment by closed validated outer-root slabs."""
import sys, time
from range_cauchy import arb,GEOM,interpolation_geometry,certify
n=14
GEOM[n]=interpolation_geometry(n)
R,rx,err=map(arb,['.00025','.000002','.0000000004'])
start=time.monotonic()
def slab(i,lo,hi,depth=0):
    c=(hi+lo)/2;r=(hi-lo)/2
    for radius in (R,arb('.00017'),arb('.0001')):
        try:
            if certify(c,r,n,radius,rx,err,False):return 1
        except (AssertionError,ValueError,ZeroDivisionError):pass
    assert depth<4, (i,lo,hi)
    return slab(i,lo,c,depth+1)+slab(i,c,hi,depth+1)
lo,hi=(map(int,sys.argv[1:3]) if len(sys.argv)>1 else (0,1000))
total=0
for i in range(lo,hi):
    total+=slab(i,arb(i)/20000,arb(i+1)/20000)
    if i==lo or (i+1)%10==0 or i+1==hi: print('outer certified',lo,i+1,'of',hi,'subslabs',total,'seconds',round(time.monotonic()-start,2),flush=True)
print('PASS outer segment',lo,hi,total,flush=True)
