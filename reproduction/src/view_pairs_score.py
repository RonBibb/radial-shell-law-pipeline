"""Compare inferred two-direction bands with withheld generating values from the proper-time evolution."""
import json,sys
from pathlib import Path
from flint import arb as F,ctx
ctx.prec=220
def box(x):return F(x[0]).union(F(x[1]))
def run(truth,guess):
    t=json.loads(Path(truth).read_text());g=json.loads(Path(guess).read_text())
    for label,data in g.items():
        for k in ('m','M','area_pressure'):
            assert box(data[k]).contains(F(t[k])),(k,label,data[k],t[k])
        for i,b in enumerate(data['R']):assert box(b).contains(F(t['states'][i][0]))
        if label=='nominal':assert 2*box(data['M']).rad()/F(t['M']) <F('.01')
        print(label,'fractional full mass width and absolute full scaled pressure width',
              float(2*box(data['M']).rad()/F(t['M'])),float(2*box(data['area_pressure']).rad()))
    print('PASS independently generated source masses, both tagged radii and finite area pressure enclosed')
if __name__=='__main__':run(*sys.argv[1:])
