"""Two passively detected line ratios at distinct known radii, for constant-slope and nonlinear action controls."""
import json,sys
from flint import arb as F
from kinetic_certificate import one,stiff,e0,u,m,M,gap,panel_integral
from flux_cover import energy,cells
from pathlib import Path

def sigma(r,w):
    l=2*(one/r).log();al=1+w
    return e0+e0*(1+u/2)*((al*l).exp()-1)/al

def ratio(r,E):
    bp=gap/E-E/(2*r);f=1-2*M/r;v=(bp*bp-f).sqrt()
    assert bp>0 and v>0
    return f/(bp+v)

def main(out):
    rs=[F('.88'),F('.75')];dest=Path(out)
    for R in cells('.75','1',2048):
        eu=stiff(R);el=energy(R,F(0))
        assert gap/eu-eu/(2*R)>0
        assert ((gap/eu+eu/(2*R))**2-1+2*m/R)>0
        assert (m-F('.01'))/F('.168')-F('.168')/(2*R)-gap/el-el/(2*R)>0
    for tag in ('bi99','bi90','single','mixture'):
        values=[]
        for r in rs:
            if tag.startswith('bi'):E=energy(r,F('.99') if tag=='bi99' else F('.9'))
            elif tag=='single':E=r*r*sigma(r,F('.67'))
            else:E=r*r*(F('.4')*sigma(r,F('.12'))+F('.6')*sigma(r,F('.91')))
            g=ratio(r,E)
            assert g.rad()<F('1e-40')
            values.append(g.str(40))
        with (dest/(tag+'.json')).open('x') as ff:
            json.dump({'g':values,'r':['.88','.75'],'m':m.str(42),'M':M.str(42),'pre_masses':['.01','.1'],'b':'1'},ff)
        print(tag,values)
    print('PASS forward generation with common entire causal-class guards and zero matter parameters in the two readings')
if __name__=='__main__':main(sys.argv[1])
