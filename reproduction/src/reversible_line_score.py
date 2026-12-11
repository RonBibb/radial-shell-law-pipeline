"""Independent proper-time scoring. The true reversible clock integral alone pairs each saved inversion request."""
from pathlib import Path
import json,sys
from flint import arb as F,arb_series as S
from reversible_line_forward import H,cinit,turn,coefficients,acceleration,m,M,one
from kinetic_certificate import e0,u
from flux_cover import energy
def read(b):return F(b[0]).union(F(b[1]))
def run(obs,file,hidden_turn=None):
    raw=json.loads(Path(file).read_text());t=json.loads(Path(obs).read_text())
    assert read(raw['m']).contains(F(t['m'])) and read(raw['M']).contains(F(t['M']))
    if hidden_turn:
        ht=json.loads(Path(hidden_turn).read_text())
        # The stripped timestamp is rounded; its forward drift is below 2e-14.
        turn_time=F(ht['tick'])/ht['scale']+F(0,'2e-14')
        assert read(raw['turn']).contains(turn_time)
        print('withheld turn, full timing enclosure width',turn_time.str(15),float(2*read(raw['turn']).rad()))
    req=[F(row['phase']) for row in raw['states']]
    r=turn();v=F(0);z=F(0);dt=F('0.002');index=0
    while index<len(req):
        R=r+F(0).union(dt)*(v+F(0,dt));V=v+F(0,dt)
        assert abs(acceleration(R))<1 and R<1
        rr,vv=coefficients(r,v,6);rb,vb=coefficients(R,V,7)
        initial=H(S(rr,prec=7));tube=H(S(rb,prec=7))
        zz=[z]+[initial[i]/(i+1) for i in range(6)]
        def evalp(cs,bound,h):
            a=bound
            for c in reversed(cs):a=a*h+c
            return a
        zn=evalp(zz,tube[6]/7,dt)
        if zn>req[index]:
            lo,hi=F(0),dt
            for j in range(95):
                b=(lo+hi)/2;cur=evalp(zz,tube[6]/7,b)
                if cur<req[index]:lo=b
                elif cur>req[index]:hi=b
                else:break
            rr0=evalp(rr,rb[7],lo.union(hi));carrier=H(rr0);E=energy(rr0,cinit)
            D=E/rr0**2;Pr=e0*(1+u/2)/rr0**4/(cinit+(1-cinit)/rr0**4).sqrt()-D
            row=raw['states'][index]
            bounds=[read(x) for x in (row['values'] if hidden_turn else row['bands'])]
            truth=[rr0,D,Pr] if hidden_turn else [rr0,carrier,D,Pr]
            assert all(bd.contains(tr) for bd,tr in zip(bounds,truth)),(index,bounds,truth)
            print('phase, independently propagated state, certified full widths',req[index].str(8),[z.str(9) for z in truth],[float(2*z.rad()) for z in bounds])
            index+=1
        r,v,z=evalp(rr,rb[7],dt),evalp(vv,vb[7],dt),zn
    widths=[float(2*read(raw[k]).rad()) for k in ('m','M')]
    mass_tot=[read(raw[k]).str(12) for k in ('m','M')]
    print('actual widths for inner and outer mass, enclosures',widths,mass_tot)
    if hidden_turn:
        assert max(widths)<.05
        print('PASS independent withheld turn, masses, and all three timing-only material states')
        return
    assert max(widths)<.012
    assert not read(raw['states'][0]['bands'][1]).overlaps(read(raw['states'][-1]['bands'][1]))
    print('PASS independent proper-clock truth, both gravitational masses, and incompatible constant emission law')
if __name__=='__main__':run(*sys.argv[1:])
