"""Rigorous finite receiver bins and separately retained truth from a strictly causal calibration."""
from flint import arb as F,arb_series as S
from line_scale_alias import reference,gamma,e0,h0,u,m,M,one
from pathlib import Path
import json,sys

def coefficients(r,n):
    terms=[r]
    for i in range(n):
        R=S(terms,prec=n+1)
        terms.append(reference(R)[1][i]/(i+1))
    return terms

def run(dest,n):
    folder=Path(dest);dt=F('.9')/n;scale=10**10;eps=F('1e-8')
    r=one;obs=[];truth=[]
    for i in range(n+1):
        g,v,E=reference(r);D=E/r**2;P=e0*u/2+gamma*(D-e0)
        # A deterministic changing nuisance drives readings away from the centers.
        noise=(((i*719)%173)-86)*eps/120
        quant=int(round(float(g+noise)*scale));val=F(quant)/scale
        assert abs(val-g)<eps
        obs.append(quant);truth.append([r.str(30),D.str(30),P.str(30)])
        if i==n:break
        tube=r.union(r-dt/2)
        assert reference(tube)[1]<0 and reference(tube)[1]>F('-.5')
        whole=coefficients(tube,6);init=coefficients(r,5)
        nxt=whole[6]
        for k in range(5,-1,-1):nxt=nxt*dt+init[k]
        r=nxt
    print('terminal validated radius and numerical enclosure radius',r.str(18),r.rad().str(8))
    assert r>F('.86') and r.rad()<eps/32,(r,r.rad())
    with (folder/'line_bins.json').open('x') as f:
        json.dump({'end':'.9','frequency_denominator':scale,'error':'1e-8','bins':obs,
                   'pre_masses':['.01','.1'],'launch_radius':'1',
                   'dust_delta':['.168','.172'],'dust_eta':['.95','1.05']},f)
    with (folder/'withheld_truth.json').open('x') as f:
        json.dump({'units':'R,4pi_sigma,4pi_p','m':m.str(30),'M':M.str(30),'rows':truth},f)
    print('samples, terminal radius, maximum allowed abs frequency error, true squared sound speed',n+1,r.str(15),eps.str(5),gamma.str(5))
    print('PASS all finite noisy frequency bins contain the validated coupled shell/light solution')
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]))
