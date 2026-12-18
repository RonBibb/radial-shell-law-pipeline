"""Separate the two exact mass endpoints by adding the 0.86-radius pair."""
from flint import arb
from missed_join_finite import (mass,outer_constraints,core_time,w0,inner,mid,
                              original_state,endpoint_density)
from check_fourth_mark import off_mark,extra,H,M,square

if __name__=='__main__':
    _,ref_state=outer_constraints(mass,[arb(0)]*4)
    reference_first,_=core_time(mass,ref_state,w0,arb('.712').union(arb('.715')))
    m=arb('.0231091539').union(arb('.0231091540'))
    di=endpoint_density(inner,original_state(inner)[0],m)
    dj=endpoint_density(mid,original_state(mid)[0],m)
    ni,nj=1/square(inner),1/square(mid)
    y=(di-dj)/(ni-nj)
    ref=off_mark(mass,ref_state)
    rival=off_mark(m,(di,ni*y))
    tortoise=extra+2*M*(extra/(2*M)-1).log()
    for label,(flight,fin,fout) in [('generating',ref),('minimum-mass',rival)]:
        t=reference_first+flight
        print(label,'U-in, F-in, U-out, F-out:',
              *[v.str(16) for v in (-t-tortoise,fin,t-tortoise,fout)])
    dt=rival[0]-ref[0]
    delta=(-dt,rival[1]-ref[1],dt,rival[2]-ref[2])
    assert all(abs(delta[3])>abs(v) for v in delta[:3])
    print('rival minus generating, normalized U-in, F-in, U-out, F-out:',
          *[v.str(12) for v in delta])
    print('smallest common coordinate error radius for this pair of exact mass endpoints:',
          (abs(delta[3])/2).str(12))
    print('PASS strictly separated outgoing frequencies at the fourth mark.')
