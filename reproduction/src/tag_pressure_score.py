"""Check withheld material pressures against every sparse compatible interval and nesting at common tags."""
import json,sys
from pathlib import Path
from flint import arb as F
from tag_pressure_chain import e0,u,h0

def run(truth_dir,bands_dir):
    for path in sorted(Path(truth_dir).glob('*_truth.json')):
        case=path.name.split('_')[0];raw=json.loads(path.read_text())['data']
        allbands=json.loads((Path(bands_dir)/(case+'_bands.json')).read_text())
        previous=None
        for stride in sorted(map(int,allbands),reverse=True):
            bands=[[F(a),F(b)] for a,b in allbands[str(stride)]]
            for i,(lo,hi) in enumerate(bands):
                true=(F(raw[i*stride][1])-e0*u/2)/h0
                assert lo.lower()<=true.upper() and hi.upper()>=true.lower(),(case,stride,i)
                if case in ('A','B','C') and i:
                    assert lo<true<hi
                elif case in ('D','E'):
                    assert lo.overlaps(true) and hi.overlaps(true)
            if previous and case in ('A','B','C'):
                for i,(plo,phi) in enumerate(previous):
                    lo,hi=bands[2*i]
                    assert lo.upper()>=plo.lower() and hi.lower()<=phi.upper()
            previous=bands
        print('case, most resolved terminal pressure difference normalized by launch enthalpy, lower/true/upper',
              case,bands[-1][0].str(9),true.str(9),bands[-1][1].str(9))
    print('PASS every withheld weak and strict stress across six nested tag sets and five action laws')
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
