import sys,json
from flint import arb as F
def main(hidden,inferred):
    t=json.load(open(hidden));reports=json.load(open(inferred));truth=[F(t[k]) for k in ('rest_scale','r','M')]
    for label,zs in reports.items():
        if zs is None:continue
        b=[F(p[0]).union(F(p[1])) for p in zs]
        assert all(x.contains(y) for x,y in zip(b,truth)),(b,truth)
        rel=[2*x.rad()/abs(y) for x,y in zip(b,truth)]
        if label=='nominal':assert max(rel)<F('.04'),rel
        print('case, certified relative full widths carrier/turn-radius/exterior-mass',label,[x.str(8) for x in rel])
    print('PASS withheld carrier, turn radius and exterior mass jointly covered')
if __name__=='__main__':main(*sys.argv[1:])
