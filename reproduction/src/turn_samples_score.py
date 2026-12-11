"""Compare independent finite sound-speed enclosures against the withheld truth."""
import json,sys
from flint import arb as F
def run(truth,bands):
    ref=json.load(open(truth));c,a=F(ref['c']),F(ref['a']);prev=None
    for row in json.load(open(bands)):
        co=F(row['c'][0]).union(F(row['c'][1]));acc=F(row['a'][0]).union(F(row['a'][1]))
        assert co.contains(c) and acc.contains(a)
        wid=2*co.rad()
        if prev is not None:assert wid<prev
        print('noise, certified full width for pointwise c and expected truth',row['eps'],wid.str(8),c.str(12))
        prev=wid
    assert wid<F('.01')
    print('PASS withheld turn acceleration and sound speed enclosed at every noise resolution')
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
