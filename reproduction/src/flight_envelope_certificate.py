"""Sharp flight-time endpoints for a regular band of the near-saturation shell.
Install beside causal_tags_forward.py and kinetic_certificate.py. Uses python-flint.
The two extremal material laws share endpoint densities and pressures with the
reference. Outside this band each is joined to the same original rebounding shell.
"""
from flint import arb, ctx
import causal_tags_forward as model
from kinetic_certificate import panel_integral


def endpoint(n, piece):
    density, enthalpy = model.state(1/n.sqrt(),piece)
    return density, enthalpy/n


def leg_clock(n, rho):
    # n=1/R^2 increases inward. E=4*pi*R^2*sigma=rho/n.
    root = n.sqrt()
    energy = rho/n
    boost = (model.M-model.m)/energy-energy*root/2
    lapse = 1-2*model.M*root
    return boost/(2*n*root*lapse*(boost**2-lapse).sqrt())


def extremum(segments, initial_density, a, b, terminal_density):
    rho, time, left = initial_density, arb(0), a
    for right, constant, linear in segments:
        # s(n) = constant + linear*n on this piece.
        assert right > left
        def density(n):
            return rho+(n-left)*(constant+linear*(n+left)/2)
        def integrand(n):
            return leg_clock(n,density(n))
        clock = panel_integral(integrand,left,right,2048)
        # A finite positive interval on every panel requires a regular
        # positive square root. Strict ordinary boost is also checked.
        for i in range(2048):
            cell=(left+(right-left)*i/2048).union(left+(right-left)*(i+1)/2048)
            energy=density(cell)/cell
            root=cell.sqrt()
            boost=(model.M-model.m)/energy-energy*root/2
            lapse=1-2*model.M*root
            assert lapse>0 and energy>0 and boost>0 and boost**2>lapse
        assert clock>0
        time+=clock
        rho=density(right)
        left=right
    assert (rho-terminal_density).contains(0)
    return time


def main():
    ctx.prec=192
    model.soft=arb('.001')
    model.hard=1-model.soft
    outer,inner=arb('.98'),arb('.72')
    a,b=1/outer**2,1/inner**2
    initial,u=endpoint(a,0)
    terminal,v=endpoint(b,2)
    delta=terminal-initial
    # Late rise. The transition starts at t and ends at t*v/u.
    t=2*u*(b*v-a*u-delta)/(v*v-u*u)
    lower=extremum([(t,u,0),(t*v/u,0,u/t),(b,v,0)],initial,a,b,terminal)
    # Rise, plateau, rise. The continuous plateau height is k.
    k=((2*delta-b*v+a*u)/(b/v-a/u)).sqrt()
    upper=extremum([(a*k/u,0,u/a),(b*k/v,k,0),(b,0,v/b)],initial,a,b,terminal)
    original=arb(0)
    for left,right,piece in [(a,1/model.switch**2,0),(1/model.switch**2,1/model.last**2,1),(1/model.last**2,b,2)]:
        def clock(n):
            return leg_clock(n,model.state(1/n.sqrt(),piece)[0])
        original+=panel_integral(clock,left,right,2048)
    assert lower<original<upper
    fraction=(upper-lower)/original
    assert fraction>arb('.11')
    print('One-leg coordinate times in launch-radius units, R=.72 to .98')
    for name,val in [('Sharp lower endpoint',lower),('Reference orbit',original),('Sharp upper endpoint',upper),('Width/reference',fraction)]:
        print(name,val.str(15))
    print('PASS: both extremal laws traverse, match the endpoint states, and realize distinct clocks.')


if __name__=='__main__':
    main()
