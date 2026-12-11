"""Compare the line-only inversions with withheld source, motion, energy and pressure."""
import sys
from pathlib import Path
import numpy as np

def run(source,recover):
    folder=Path(source);dest=Path(recover)
    for f in sorted(folder.glob('*_truth.npz')):
        name=f.name.split('_')[0];truth=np.load(f);initial=None
        for step in (32,8,2,1):
            k=np.load(dest/(name+'_'+str(step)+'_reconstruction.npz'))
            error=np.array([np.max(np.abs(k[key]-truth[key])) for key in ('m','M','R','V','E','P')])
            assert all(np.isfinite(error))
            if initial is None:initial=error
            print('trial, stride, max errors in m M R V E and 4pi p',name,step,*[f'{n:.5g}' for n in error])
        assert max(error)<2e-6 and max(error)<.01*max(initial),(error,initial)
        if max(truth['V'])>0:
            near=np.argmin(abs(truth['V']))
            print('turning-sample signed velocity and pressure error',name,truth['V'][near],abs(truth['P'][near]-k['P'][near]))
    print('PASS withheld mass and constitutive trajectories including the radial turning point')
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
