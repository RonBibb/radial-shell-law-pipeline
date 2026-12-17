"""Generate four paired emissions on the near-saturation shell. Uses python-flint.
Place alongside causal_tags_forward.py and kinetic_certificate.py. The receiver
file contains only integer times/frequencies, units, errors and pair membership.
"""
import json
import sys
from pathlib import Path
from flint import arb, ctx
import causal_tags_forward as model
from kinetic_certificate import panel_integral

RADIUS_PIECES = (('.72', 2), ('.83', 2), ('.86', 1), ('.87', 1))


def turn_radius():
    lo, hi = arb('.71'), arb('.72')
    assert model.Q(lo, 2) < 0 < model.Q(hi, 2)
    for _ in range(150):
        mid = (lo + hi) / 2
        value = model.Q(mid, 2)
        if value > 0:
            hi = mid
        elif value < 0:
            lo = mid
        else:
            break
    return lo.union(hi)


def inner_clock(turn):
    # On this stiff piece E(r) = a*r^2 + b/r^2. Form divided differences
    # analytically, including at r=turn. Integrate in z=sqrt(r-turn).
    d, enthalpy = model.state(model.last, 2)
    a, b = d - enthalpy / 2, enthalpy * model.last**4 / 2
    et = a * turn**2 + b / turn**2
    def integrand(z):
        r = turn + z**2
        er = a*r*r + b/(r*r)
        slope = (r+turn) * (a-b/(r*r*turn*turn))
        boost_slope = -(model.M-model.m)*slope/(er*et) - (turn*slope-et)/(2*r*turn)
        q_slope = (model.B(r,2)+model.B(turn,2))*boost_slope - 2*model.M/(r*turn)
        return 2*model.B(r,2) / ((1-2*model.M/r)*q_slope.sqrt())
    return integrand


def main(destination):
    ctx.prec = 192
    model.soft = arb('.001')
    model.hard = 1 - model.soft
    turn = turn_radius()
    clock = inner_clock(turn)
    unit = 10**12
    carrier = arb('1.37')
    error = arb('2e-12')
    def digitize(x):
        value = round(float(x.mid())*unit)
        assert abs(x - arb(value)/unit) < error
        return value
    def outer_time(r):
        return model.B(r, 1)/((1-2*model.M/r)*model.Q(r,1).sqrt())
    tags = []
    truth = []
    t, previous_z, previous_outer = arb(0), arb(0), model.last
    for radius, piece in RADIUS_PIECES:
        r = arb(radius)
        inner = r if piece == 2 else model.last
        z = (inner-turn).sqrt()
        if z > previous_z:
            t += panel_integral(clock, previous_z, z, 2048)
            previous_z = z
        if piece == 1:
            t += panel_integral(outer_time, previous_outer, r, 1024)
            previous_outer = r
        boost = model.B(r, piece)
        v = model.Q(r,piece).sqrt()
        tortoise = r+2*model.M*(r/(2*model.M)-1).log()
        pair = [[digitize(4+sign*t-tortoise),digitize(carrier*(boost+sign*v))]
                for sign in (-1,1)]
        tags.append({'pair':pair})
        truth.append({'radius':radius, 'boost':boost.str(20)})
    output = Path(destination)
    output.mkdir(parents=True,exist_ok=True)
    for name, record in [('four-pair-optical.json',{'tags':tags,'unit':unit,
            'frequency_error':'2e-12','timing_error':'2e-12'}),
            ('four-pair-truth.json',{'M':model.M.str(20),'m':model.m.str(20),
             'turn':turn.str(20),'H':carrier.str(20),'nodes':truth})]:
        (output/name).write_text(json.dumps(record,indent=2)+'\n')
    print('PASS: four rounded paired timestamps and frequencies enclosed to 2e-12.')
    print('True simple turn:',turn.str(17))


if __name__=='__main__':
    main(sys.argv[1])
