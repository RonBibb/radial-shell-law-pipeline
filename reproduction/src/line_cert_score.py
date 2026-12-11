"""Score frozen frequency-only intervals against separately propagated truth at every receiver time."""
from pathlib import Path
from flint import arb as F
import json,sys
def read(p):return F(p[0]).union(F(p[1]))
def run(truth,out):
    true=json.loads(Path(truth).read_text())
    files=sorted(Path(out).glob('bands_*.json'))
    assert files
    for f in files:
        data=json.loads(f.read_text());s=data['stride'];sample=true['rows'][::s]
        assert len(sample)==len(data['rows'])
        assert read(data['M']).contains(F(true['M'])) and read(data['m']).contains(F(true['m']))
        for ref,inv in zip(sample,data['rows']):
            assert all(read(y).contains(F(x)) for x,y in zip(ref,inv)),(s,ref,inv)
        mean=read(data['mean'])
        assert mean.contains(F('.65'))
        print('samples and mean squared sound speed endpoints',len(sample),mean.lower().str(13),mean.upper().str(13))
        if s==1:assert mean<F('.7') and mean>F('.6'),mean
    print('PASS every withheld R and stress enclosure covered; finite line rejects a stiff approach')
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
