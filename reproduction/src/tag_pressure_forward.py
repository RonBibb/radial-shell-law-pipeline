"""Independent normalized spectra and withheld stresses at labelled radii on the benchmark first flight."""
import json
import sys
from pathlib import Path
from flint import arb as F, ctx
from kinetic_certificate import one,e0,u,m,M
from sector_inverse import line_from_dens
from flux_cover import cells,energy
from kinetic_certificate import stiff
ctx.prec=200
h0=e0*(1+u/2)

def states(r, spec):
    s=1/r**2
    if spec[0]=='gauge':
        c=F(spec[1]); w=(c+(1-c)*s**2).sqrt()
        return e0+h0*(s**2-1)/(1+w), h0*s**2/w
    rho=e0; h=F(0)
    for weight, rate in spec:
        q=F(weight); a=1+F(rate)
        rho+=q*h0*(s**a-1)/a; h+=q*h0*s**a
    return rho,h

def run(dest, n):
    dest=Path(dest)
    cas={'A':[('1','.65')], 'B':('gauge','.90'), 'C':[('.4','.12'),('.6','.91')],
         'D':[('1','1')], 'E':[('1','0')]}
    margins=[one]*3
    for r in cells('.75','1',2048):
        eu,el=stiff(r),energy(r,F(0))
        qm=((M-m)/eu+eu/(2*r))**2-1+2*m/r
        root=(M-m)/eu-eu/(2*r)
        dust=(m-F('.01'))/F('.168')-F('.168')/(2*r)-(M-m)/el-el/(2*r)
        assert qm>0 and root>0 and dust>0
        margins=[min(x,y.lower()) for x,y in zip(margins,[qm,root,dust])]
    for name,spec in cas.items():
        obs=[];truth=[]
        for i in range(n+1):
            r=1-F(i)/(4*n); rho,h=states(r,spec); g=line_from_dens(r,rho,m,M)
            assert g>0 and g.rad()<F('1e-38')
            obs.append(g.str(39));truth.append([rho.str(39),(h-rho).str(39)])
        for postfix,rows in [('observed',obs),('truth',truth)]:
            with (dest/(name+'_'+postfix+'.json')).open('x') as f:
                json.dump({'r_index':'R_i=1-i/(4N)','N':n,'pre_masses':['.01','.1'],
                           'm':m.str(43),'M':M.str(43),'data':rows},f)
    print('N+1 per specimen, lower Q/branch/dust margins',n+1,[v.str(10) for v in margins])
    print('PASS forward synthetic tagged line ratios and separately held surface stresses')
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]))
