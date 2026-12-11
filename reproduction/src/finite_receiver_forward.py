"""Convert the synthetic infinity record to the calibrated proper clock and frequency of two finite static receivers."""
import json
import sys
from fractions import Fraction
from pathlib import Path
from flint import arb as F, ctx
ctx.prec=240

def run(record, truth, dest):
    data = json.loads(Path(record).read_text())
    source = json.loads(Path(truth).read_text())
    for name, radius in [('near', Fraction(67,45)), ('far', Fraction(5360,591))]:
        mass = Fraction(268,1000)
        assert F(source['M']).contains(F(mass.numerator)/mass.denominator)
        lapse = 1 - 2*mass/radius
        from math import isqrt
        ratio = Fraction(isqrt(lapse.numerator), isqrt(lapse.denominator))
        assert ratio**2 == lapse and radius > 1
        p,q = ratio.numerator,ratio.denominator
        zeta = F(p)/q
        finite = dict(data)
        finite.update({'samples':[(t*p*p, f*q*q) for t,f in data['samples']],
                       'scale':data['scale']*p*q, 'receiver_radius':[radius.numerator,radius.denominator],
                       'uniform_error':(F(data['uniform_error'])/zeta).upper().str(22),
                       'stamp_error':(F(data['stamp_error'])*zeta).upper().str(22)})
        with (Path(dest)/(name+'.json')).open('x') as stream:
            json.dump(finite,stream)
        print(name, 'receiver radius, proper rate', str(radius), str(ratio))
    print('PASS proper time and local frequency records with exact rational dimensional transformations')
if __name__=='__main__':run(*sys.argv[1:])
