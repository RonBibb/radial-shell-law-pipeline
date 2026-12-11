"""Generate two paired records via proper-time evolution and the travel time of direct outward geodesics."""
import json,sys
from pathlib import Path
from flint import arb as F,arb_series as S,ctx
from kinetic_certificate import M,m,one,panel_integral
from turn_samples_forward import cinit,turn,acceleration,coefficients
from reversible_line_forward import H
from flux_cover import energy
ctx.prec=220
def integ(fn,n=96):
    return panel_integral(fn,F(0),one,n)
def ray(r,psi):
    mu=2*M/r
    def angular(a):
        return integ(lambda y:a/(1-a*a*y*y*(1-mu*y)).sqrt())
    a,b=F(0),psi
    assert angular(b)>psi
    for _ in range(64):
        c=(a+b)/2; value=angular(c)
        if value<psi:a=c
        elif value>psi:b=c
        else:break
    q=a.union(b)
    def delay(y):
        c=(1-q*q*y*y*(1-mu*y)).sqrt()
        return r*q*q/(c*(1+c))
    return (1-(1-mu)*q*q).sqrt(),integ(delay)
def proper_events():
    r=turn();v=F(0);t=F(0);dt=F('.002');out=[]
    def value(coeff,last,h):
        for z in reversed(coeff):last=last*h+z
        return last
    for i in range(1,1451):
        R=r+F(0).union(dt)*(v+F(0,dt));V=v+F(0,dt)
        assert abs(acceleration(R))<1 and R>F('.65') and R<1
        rc,vc=coefficients(r,v,6);rb,vb=coefficients(R,V,7)
        def rate(z,w):
            f=1-2*M/z
            return (f+w*w).sqrt()/f
        tn=rate(S(rc,prec=7),S(vc,prec=7));tb=rate(S(rb,prec=7),S(vb,prec=7))
        t=value([t]+[tn[i]/(i+1) for i in range(6)],tb[6]/7,dt)
        r=value(rc,rb[7],dt);v=value(vc,vb[7],dt)
        if i in (700,1450):out.append((r,v,t))
    return out
def packed(x,eps):
    k=round(float(x)*10**12)
    assert abs(x-F(k)/10**12)<eps,(x,k,eps)
    return k
def run(dest):
    dest=Path(dest);events=proper_events()
    for name,psi in [('oblique',F('.66')),('narrow',F('.14'))]:
        lines=[];ptruth=[];ener=[];radii=[]
        for r,v,t in events:
            cos,dt=ray(r,psi);f=1-2*M/r;bp=(v*v+f).sqrt()
            rstar=r+2*M*(r/(2*M)-1).log()
            E=energy(r,cinit);ener.append(E);radii.append(r)
            channels=[]
            for j,(c,delay,carrier) in enumerate(((one,F(0),H(r)),(cos,dt,1+F('.21')*(7*r).cos()))):
                pairs=[]
                for sign in (-1,1):
                    Fobs=carrier*f/(bp-sign*c*v)
                    U=sign*t-rstar+delay+(3 if j==0 else -7)
                    pairs.append([packed(U,F('1e-8')),packed(Fobs,F('1e-8'))])
                channels.append(pairs)
            lines.append(channels);ptruth.append([r.str(26),v.str(26),cos.str(16)])
        density=ener[0]/radii[0]**2
        d={'angle':psi.mid().str(14),'unit':10**12,'timing_error':'1e-8','frequency_error':'1e-8',
           'surface_density_at_first_tag_times_4pi':packed(density,F('1e-8')),'density_error':'1e-8',
           'tags':lines}
        with (dest/(name+'.json')).open('x') as stream:json.dump(d,stream)
        pbar=(ener[0]-ener[1])/(radii[1]**2-radii[0]**2)
        with (dest/(name+'_truth.json')).open('x') as stream:
            json.dump({'M':M.str(30),'m':m.str(30),'states':ptruth,'area_pressure':pbar.str(26)},stream)
        print(name,'psi, withheld R/V/cos, area pressure',psi.str(5),ptruth,pbar.str(12))
    print('PASS independent proper-time and geodesic flight forward records, two unequal reversible carriers')
if __name__=='__main__':run(sys.argv[1])
