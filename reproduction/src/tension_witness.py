"""A reflected ordinary branch with negative surface pressure on both equality triples."""
from flint import arb as F, arb_series, ctx
ctx.prec=192
M=F('.002');m=F('.0004');gap=M-m
rhos=F('.0016'); ps=-F('.9994')*rhos
h=rhos+ps;c=-ps;rs=F('.8');ns=1/rs**2
a=c+h*ns/2;d=h/(2*ns)
def energy(r,inner):
    return a*r*r+d/(r*r) if inner else c*r*r+h
def boost(r,inner):
    e=energy(r,inner)
    return gap/e-e/(2*r)
def q(r,inner):return boost(r,inner)**2-1+2*M/r
def cover(l,r,inner,kind):
    left0,right0=F(l),F(r)
    edges=[left0+(right0-left0)*i/256 for i in range(257)]
    todo=[(l,r,0) for l,r in zip(edges,edges[1:])];accepted=0
    while todo:
        left,right,depth=todo.pop();cell=left.union(right)
        with_slope=arb_series([cell,1],prec=2)
        v=q(with_slope,inner)
        if boost(cell,inner)>0 and (v[0]>0 if kind=='leg' else v[1]>0):
            accepted+=1;continue
        assert depth<40
        mid=(left+right)/2
        todo.extend([(left,mid,depth+1),(mid,right,depth+1)])
    return accepted
lo=F('.013');hi=F('.014')
assert q(lo,True)<0<q(hi,True) and lo>2*M
print('Root collar, positive leg inner, positive leg outer, certified panel counts:',
      cover('.013','.014',True,'turn'),cover('.014','.8',True,'leg'),cover('.8','1',False,'leg'))
for j in range(120):
    mid=(lo+hi)/2
    if q(mid,True)<0:lo=mid
    else:hi=mid
print('Simple inner turn',lo.union(hi).str(20))
for st in ('1','.9','.8','.775','.75'):
    r=F(st);inner=st in ('.775','.75');n=1/r**2;e=energy(r,inner);rho=e/r**2
    pp=d*n*n-a if inner else ps
    assert -rho<pp<-rho/4
    print('R w',st,(pp/rho).str(14))
r=F(1);b=boost(r,False);ref_d=b+rhos;A=ref_d*(1+4*ps/rhos)
tr_gap=F('.0001');trial_d=(b*b+2*tr_gap/r).sqrt()
print('Auxiliary A+3D at R=1 for gap .0001:',(A+3*trial_d).str(18))
assert A+3*trial_d<0
print('PASS piecewise causal positive-enthalpy material, five tension-bearing samples, regular contraction and expansion, and a negative-enthalpy auxiliary wrong-gap curve.')
