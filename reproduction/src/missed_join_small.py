"""Strict outer and absolute inner face signs at m=m_ref−0.001.

The two radial constraints use the generating nodal boosts; the two clock
constraints use the generating inter-mark times. The inner observable uses
the ACTUAL propagated two-component state across the full outer box.
"""
from flint import arb, arb_mat
from missed_join_finite import (mass,outer_constraints,core_time,jacobian,w0,
                                outer,inner,mid,z0,one,advance,original_state,
                                endpoint_density,M,square)
zero=arb(0)
offset=arb('.001')
m=mass-offset
# These approximate centers are proposals. All subsequent sign checks are directed.
seed=list(map(arb,['.0000561374','.00132227069','.003342171576','.001547259486']))
w=arb('.83960517308921')
target,sref=outer_constraints(mass,[zero]*4,check=True)
initial_clock,base_turn=core_time(mass,sref,w0,arb('.712').union(arb('.715')))
def condition(x): return arb_mat([[a-b] for a,b in zip(outer_constraints(m,x)[0],target)])
for _ in range(3):
    d=jacobian(m,seed).solve(condition(seed))
    seed=[(v-d[j,0]).mid() for j,v in enumerate(seed)]
rad=arb('5e-13')
X=[v+arb(0,rad.upper()) for v in seed]
J=jacobian(m,X)
P=arb_mat([[J[i,j].mid() for j in range(4)] for i in range(4)]).inv()
ident=arb_mat([[int(i==j) for j in range(4)] for i in range(4)])
rem=ident-P*J
q=max(sum(abs(rem[i,j]).upper() for j in range(4)).upper() for i in range(4))
img=max(abs(v).upper() for v in P*condition(seed))+q*rad
assert q<1 and img<rad
_,state=outer_constraints(m,X,check=True)
guard=arb('5e-7')
wl,wr=w-guard,w+guard
turn_box=arb('.7127').union(arb('.7141'))
time_l,_=core_time(m,state,wl,turn_box)
time_r,_=core_time(m,state,wr,turn_box)
left=time_l-initial_clock
right=time_r-initial_clock
assert left>0>right
_,turn=core_time(m,state,wl.union(wr),turn_box)
# Check continuation to common launch including strict p and dominant energy.
rho=endpoint_density(outer,original_state(outer)[0],m)
h=original_state(outer)[2]+X[1]
for i in range(64):
    rr=outer+(one-outer)*(arb(i)/64).union(arb(i+1)/64)
    d,hh=advance(outer,rr,one,rho,h)
    E=d.v*square(rr); B=(M-m)/E-E/(2*rr)
    assert d.v>0 and hh.v>0 and B>0 and square(B)>1-2*M/rr
d,hh=advance(outer,one,one,rho,h)
pressure_ratio=hh.v/d.v-1
assert 0<pressure_ratio<1
print('mass, shift in switch, outer enthalpy shift, reductions',m.str(17),*(v.str(16) for v in X))
print('contraction and image/tube ratio',q.str(14),(img/rad).str(14))
print('core guard, left and right actual-state clock residuals',guard.str(9),left.str(11),right.str(11))
print('rival turn and launch p/sigma',turn.str(11),pressure_ratio.str(12))
print('PASS strictly signed five-dimensional outer/inner root box at eta=0.001')
