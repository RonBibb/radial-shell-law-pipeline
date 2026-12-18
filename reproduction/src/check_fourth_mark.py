"""Predict an extra pair for the two specific shells in the 0.05-mass witness.

Run alongside missed_join_finite.py and missed_join_witness.py. Receiver time
is in units of launch radius, frequency in the fixed observation unit, and
Schwarzschild time at the turn is zero for both noiseless records.
"""
from flint import arb
from missed_join_finite import quad, outer_constraints, core_time, refine_outer
from missed_join_witness import advance, dual, square, divroot, M, mass, inner, w0

extra = arb('.86')
H = arb('1.37')

def off_mark(m, state):
    density, enthalpy = state
    def motion(r):
        density_r, _ = advance(inner, r, arb(0), density, enthalpy)
        energy = density_r * square(r)
        boost = (M-m)/energy-energy/(2*r)
        f = 1-2*M/r
        speed = divroot(square(boost)-f)
        return boost, speed, f
    def integrand(s):
        r = inner+(extra-inner)*s
        boost, speed, f = motion(r)
        return (extra-inner)*boost/(f*speed)
    flight = quad(integrand, 32, 10, 'v')
    boost, speed, _ = motion(extra)
    return flight, H*(boost-speed).v, H*(boost+speed).v

if __name__=='__main__':
    zeros=[arb(0)]*4
    target, reference_state=outer_constraints(mass,zeros)
    inner_time,_=core_time(mass,reference_state,w0,arb('.712').union(arb('.715')))
    rival_state,_=refine_outer(target)
    ref=off_mark(mass,reference_state)
    rival=off_mark(mass-arb('.05'),rival_state)
    tortoise=extra+2*M*(extra/(2*M)-1).log()
    for label,(flight,fin,fout) in [('generating',ref),('rival',rival)]:
        t=inner_time+flight
        print(label,'U-in, F-in, U-out, F-out at R/b=.86:',
              *[v.str(17) for v in (-t-tortoise,fin,t-tortoise,fout)])
    dt = rival[0]-ref[0]
    delta = [-dt,rival[1]-ref[1],dt,rival[2]-ref[2]]
    print('rival minus generating, normalized U-in, F-in, U-out, F-out:',
          *[v.str(12) for v in delta])
    index = max(range(4),key=lambda i:float(abs(delta[i]).mid()))
    assert all(abs(delta[index])>abs(v) for i,v in enumerate(delta) if i!=index)
    print('largest coordinate index (U-in=0,F-in=1,U-out=2,F-out=3):',index)
    radius=abs(delta[index])/2
    print('first common sup-norm radius for boxes centered on these two predictions:',radius.str(13))
