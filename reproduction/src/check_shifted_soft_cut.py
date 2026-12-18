"""Unrestricted causal upper-time chord on the shifted .85--.89 cell."""
from flint import arb
from missed_join_finite import outer_constraints, quad
from missed_join_witness import (M, mass, inner,mid,original_state,
                                endpoint_density, dual, square, divroot)

def soft_time(m):
    den_in=endpoint_density(inner,original_state(inner)[0],m)
    den_mid=endpoint_density(mid,original_state(mid)[0],m)
    ni,nj=1/square(inner),1/square(mid)
    slope=(den_in-den_mid)/(ni-nj)
    intercept=den_mid-slope*nj
    def state(r):
        energy=intercept*square(r)+slope
        B=(M-m)/energy-energy/(2*r)
        f=1-2*M/r
        return energy,B,f,square(B)-f
    for i in range(64):
        r=inner+(mid-inner)*(arb(i)/64).union(arb(i+1)/64)
        E,B,f,Q=state(r)
        assert E>0 and B>0 and f>0 and Q>0
    def kernel(s):
        r=inner+(mid-inner)*s
        _,B,f,Q=state(r)
        return dual((mid-inner)*B/(f*divroot(Q)))
    return quad(kernel,32,12,'v')
if __name__=='__main__':
    target,_=outer_constraints(mass,[arb(0)]*4)
    observed=target[2]
    for trial,sign in [('0',-1),('.02310910',-1),('.02310920',1)]:
        res=soft_time(arb(trial))-observed
        print('mixed-cell trial mass, measured time, soft chord time minus target:',
              trial,observed.str(16),res.str(11))
        assert sign*res>0
    print('PASS regular upper chord at m=.02310910 is already too fast; every smaller mass is excluded by the one-sided chord comparison.')
