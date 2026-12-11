"""Quantize line ratios with a deterministic bounded instrumental offset. Launch is independently known."""
import json,sys
from pathlib import Path
from flint import arb as F
from kinetic_certificate import one

def run(folder,dest,err):
    eps=F(err);scale=10**12
    for f in sorted(Path(folder).glob('*_observed.json')):
        d=json.loads(f.read_text()); baseline=[F(z) for z in d['data']]
        for i,g in enumerate(baseline):
            if not i:continue
            jitter=eps*F((41*i)%97-48)/70
            ticks=round(float(g+jitter)*scale); recorded=F(ticks)/scale
            assert abs(recorded-g)<eps
            d['data'][i]=str(ticks//scale)+'.'+str(ticks%scale).zfill(12)
        d['error']=err
        with (Path(dest)/f.name).open('x') as ff:json.dump(d,ff)
    print('PASS perturbed sparse line records, absolute frequency error at most',err)
if __name__=='__main__':run(*sys.argv[1:])
