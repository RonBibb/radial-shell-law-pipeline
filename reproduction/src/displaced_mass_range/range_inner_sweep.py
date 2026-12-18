"""Uniform time bracket for all outer roots of the exact displaced-mark record."""
import sys,time
from range_inner_replay import do,arb
start=time.monotonic()
def solve(i,a,b,depth=0):
    c=(a+b)/2;r=(b-a)/2
    for g in ('.003','.002','.004'):
        try:
            if do(c,r,arb(g)):return 1
        except (AssertionError,ValueError,ZeroDivisionError):pass
    assert depth<6,(i,a,b)
    return solve(i,a,c,depth+1)+solve(i,c,b,depth+1)
lo,hi=map(int,sys.argv[1:3]) if len(sys.argv)>1 else (0,12500)
count=0
for i in range(lo,hi):
    count+=solve(i,arb(i)/250000,arb(i+1)/250000)
    if i==lo or (i+1)%100==0 or i+1==hi:print('inner certified',lo,i+1,'of',hi,'subslabs',count,'seconds',round(time.monotonic()-start,2),flush=True)
print('PASS inner segment',lo,hi,count,flush=True)
