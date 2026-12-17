"""Four directly paired optical readings, with no sample at the material switch.

Generate an independent synthetic receiver file. For validation the inverse
uses only measured times and frequencies. Each signed cut uses three records
for exterior calibration and the two adjacent readings on its candidate arc.
"""
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import arb, ctx
from imperfect_three import generate
from three_pair_bounds import prepare, certified_cut

def make_record(slack, output):
    with TemporaryDirectory() as work:
        left, right = (Path(work)/x for x in ('left.json','right.json'))
        generate(slack,'.87',left)
        generate(slack,'.90',right)
        one,two=(json.loads(f.read_text()) for f in (left,right))
    assert one['tags'][0]==two['tags'][0] and one['tags'][2]==two['tags'][2]
    one['tags'].insert(2,two['tags'][1])
    output.write_text(json.dumps(one,indent=2)+'\n')

def bounds(file,extra,panels=512,steps=29):
    record=json.loads(file.read_text())
    assert len(record['tags'])==4
    cuts=[]
    with TemporaryDirectory() as work:
        for side in (0,1):
            triple=Path(work)/'calibration.json'
            indices=(0,1,3) if side==0 else (0,2,3)
            rows=[record['tags'][i] for i in indices]
            triple.write_text(json.dumps({**record,'tags':rows}))
            exterior,params,measured=prepare(triple,extra)
            low,high=arb(0),exterior.lower()*63/64
            known,other=(low,high) if side==0 else (high,low)
            assert certified_cut(params,measured,known,side,panels)>0
            for _ in range(steps):
                proposal=(known+other)/2
                if certified_cut(params,measured,proposal,side,panels)>0:
                    known=proposal
                else:
                    other=proposal
            cuts.append(known)
    assert cuts[0]<cuts[1]
    return cuts

if __name__=='__main__':
    ctx.prec=192
    folder=Path(sys.argv[1]);folder.mkdir(exist_ok=True,parents=True)
    for slack,tag in [('0','exact'),('.001','near')]:
        file=folder/f'{tag}.json'
        make_record(slack,file)
        for extra in ['0','1e-8']:
            l,u=bounds(file,extra)
            print(tag,extra,'lower',l.str(15),'upper',u.str(15),'width',(u-l).str(10),flush=True)
