"""Replay a sharp flight-time interval ending at a simple turn of the model.
Uses the same numerical dependencies as flight_envelope_certificate.py.
"""
from flint import arb, ctx
import causal_tags_forward as model
from kinetic_certificate import panel_integral
from four_pair_forward import turn_radius, inner_clock
from flight_envelope_certificate import endpoint, leg_clock


def endpoint_clock(segments, initial, a, b, turn, terminal):
    rho, time, left = initial, arb(0), a
    for pos, (right, c, d) in enumerate(segments):
        assert right>left
        def density(n):
            return rho+(n-left)*(c+d*(n+left)/2)
        if pos<len(segments)-1:
            time+=panel_integral(lambda n: leg_clock(n,density(n)),left,right,2048)
        else:
            # This last material segment extends to the common simple root.
            # rho=alpha+c*n+(d/2)*n^2, E=alpha*r^2+c+(d/2)/r^2.
            alpha=rho-c*left-d*left**2/2
            et=terminal/b
            bt=(1-2*model.M/turn).sqrt()
            def regular_time(z):
                r=turn+z*z
                er=alpha*r*r+c+d/(2*r*r)
                eslope=(r+turn)*(alpha-d/(2*r*r*turn*turn))
                # Factored difference of B = gap/E - E/(2r), then of Q = B²−f.
                bslope=-(model.M-model.m)*eslope/(er*et)-(turn*eslope-et)/(2*r*turn)
                boost=(model.M-model.m)/er-er/(2*r)
                divided=(boost+bt)*bslope-2*model.M/(r*turn)
                return 2*boost/((1-2*model.M/r)*divided.sqrt())
            time+=panel_integral(regular_time,arb(0),(1/left.sqrt()-turn).sqrt(),2048)
        rho=density(right)
        left=right
    assert (rho-terminal).contains(0)
    assert time>0
    return time


def main():
    ctx.prec=192
    model.soft=arb('.001')
    model.hard=1-model.soft
    r=turn_radius()
    assert r>2*model.M
    a,b=1/arb('.98')**2,1/r**2
    initial,u=endpoint(a,0)
    terminal,v=endpoint(b,2)
    delta=terminal-initial
    B=(1-2*model.M/r).sqrt()
    D=(1-2*model.m/r).sqrt()
    assert ((terminal/b)-r*(D-B)).contains(0)
    root_derivative=(B*D*(1+4*(b*v/terminal-1))-1)/r
    assert root_derivative>0
    t=2*u*(b*v-a*u-delta)/(v*v-u*u)
    k=((2*delta-b*v+a*u)/(b/v-a/u)).sqrt()
    low=endpoint_clock([(t,u,0),(t*v/u,0,u/t),(b,v,0)],initial,a,b,r,terminal)
    high=endpoint_clock([(a*k/u,0,u/a),(b*k/v,k,0),(b,0,v/b)],initial,a,b,r,terminal)
    actual=panel_integral(inner_clock(r),arb(0),(model.last-r).sqrt(),2048)
    for l,h,p in [(1/model.switch**2,1/model.last**2,1),(a,1/model.switch**2,0)]:
        actual+=panel_integral(lambda n: leg_clock(n,model.state(1/n.sqrt(),p)[0]),l,h,2048)
    assert low<actual<high
    print('True turn radius:',r.str(16))
    print('Shared positive Q_R at the turn:',root_derivative.str(14))
    print('Sharp earliest, reference and latest half-duration to R=.98:')
    for val in [low,actual,high]:
        print(val.str(12))
    print('PASS: finite simple-turn limits include the actual absolute half-duration.')


if __name__=='__main__':
    main()
