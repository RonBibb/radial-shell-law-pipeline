"""Finite-error bounds on any causal law from the measured clock deficit.

Input: three rounded frequency/timestamp pairs only. Units use the launch
radius; rho=4*pi*sigma, pi_s=4*pi*p. A reported pressure interval is absolute
over every compatible ordinary traversing causal shell at the fixed radius.
"""
import json
from pathlib import Path
import sys
from flint import arb, arb_series, ctx
from causal_tags_inverse import K, rad
from three_pair_bounds import prepare, search, kernel
from kinetic_certificate import panel_integral

def chord_time(ms,params,indices,power,panels):
    # The mass is a shared parameter in every quadrature cell, like h and P_i.
    vals=[ms]+params
    mid=[x.mid() for x in vals]
    def k(v):return kernel(v[0],v[1:],indices,power)
    enc=panel_integral(k(mid),arb(0),arb(1),panels)
    for i,box in enumerate(vals):
        v=vals.copy();v[i]=arb_series([box,1],prec=2)
        g=k(v);d=arb(0)
        for j in range(panels):
            t=(arb(j)/panels).union(arb(j+1)/panels)
            value=g(t)
            constant=value[0] if isinstance(value,arb_series) else value
            assert constant>0 and constant.is_finite()
            d+=value[1] if isinstance(value,arb_series) else 0
        enc+=d*rad(box.rad())/panels
    return enc

def pressure_on_chord(parameters,arc,power,z):
    m,h,*tail=parameters
    products,means,span=tail[:3],tail[3:6],tail[6]
    M=span/(2*K(h,products[0],products[2]))
    gap=M-m
    coords=[]
    densities=[]
    for i in (arc+1,arc):
        r=2*M*h/(h-products[i])
        B=means[i]/h.sqrt()
        n=1/r**2
        coords.append(n**power)
        densities.append(2*gap*n/(B+(B**2+2*gap/r).sqrt()))
    slope=(densities[1]-densities[0])/(coords[1]-coords[0])
    return ((power-1)*z+coords[0])*slope-densities[0]

def centered_pressure(parameters,arc,power,z):
    value=pressure_on_chord([v.mid() for v in parameters],arc,power,z)
    for idx,x in enumerate(parameters):
        vals=parameters.copy()
        vals[idx]=arb_series([x,1],prec=2)
        derivative=pressure_on_chord(vals,arc,power,z)
        if isinstance(derivative,arb_series):
            value+=derivative[1]*rad(x.rad())
    return value

def check(ms,params,measured,arc,power,target,panels=256):
    indices=(arc,arc+1)
    # Rising compression runs from outer to inner, opposite the input order.
    h=params[0];p=params[1:4];mean=params[4:7];span=params[7]
    M=span/(2*K(h,p[0],p[2]))
    gap=M-ms
    outer,inner=arc+1,arc
    R=[2*M*h/(h-P) for P in p]
    ns=[1/r**2 for r in R]
    Bs=[s/h.sqrt() for s in mean]
    rho=[2*gap*n/(B+(B**2+2*gap/r).sqrt()) for n,B,r in zip(ns,Bs,R)]
    a,b=ns[outer],ns[inner]
    da,db=rho[outer],rho[inner]
    A,B=a**power,b**power
    drho=db-da
    measured_gap=chord_time(ms,params,indices,power,panels)-measured
    if power==2:measured_gap=-measured_gap
    assert measured_gap.upper()>=0
    minw=None
    for j in range(panels):
        t=(arb(j)/panels).union(arb(j+1)/panels)
        n=a+t*(b-a)
        # Concavity in n² and convexity in n put all actual and chord
        # energies in this common slab, even for an unmeasured material.
        r=1/n.sqrt()
        low=(da+t*(n+a)/(b+a)*drho)/n
        high=(da+t*drho)/n
        assert low>0
        v=gap/low-low/(2*r)
        f=1-2*M/r
        qmax=v*v-f
        assert v>0 and qmax>0 and gap>0
        dmin=gap/high+low/(2*r)
        # |dR/dz|=R/(2*power*n^power), dE/drho=1/n.
        w=r*dmin/(2*power*n**(power+1)*high*qmax*qmax.sqrt())
        minw=w.lower() if minw is None else min(minw,w.lower())
    D=2*measured_gap.upper()/(minw*(B-A))
    sb=2*b*drho/(b*b-a*a)
    curvature=sb/a if power==1 else sb/(4*a**3)
    uniform_p=D+power*b**power*(2*curvature*D).sqrt()
    z=1/arb(target)**(2*power)
    assert A<z<B
    dist=min((z-A).lower(),(B-z).lower())
    error=D*(1+power*z/dist)
    err=min(error.upper(),uniform_p.upper())
    lo,hi=ms.lower(),ms.upper()
    enclosed=None
    for j in range(16):
        part=(lo+(hi-lo)*j/16).union(lo+(hi-lo)*(j+1)/16)
        box=centered_pressure([part]+params,arc,power,z)+rad(err)
        enclosed=box if enclosed is None else enclosed.union(box)
    return D.upper(),uniform_p.upper(),enclosed

def main(file):
    for extra in ('0','1e-10','1e-8'):
        l,h=search(file,extra)
        _,params,measured=prepare(file,extra)
        for arc,power,target in [(0,1,'.86'),(1,2,'.93')]:
            cells=8
            worst_d=arb(0);worst_p=arb(0);pi=None
            for j in range(cells):
                cell=(l+(h-l)*j/cells).union(l+(h-l)*(j+1)/cells)
                d,pe,p=check(cell,params,measured[arc],arc,power,target)
                worst_d=max(d,worst_d);worst_p=max(pe,worst_p)
                pi=p if pi is None else pi.union(p)
            print('Extra',extra,'R',target,'max density and pressure distance to own chord',worst_d.str(8),worst_p.str(8),
                  'absolute pressure interval',pi.lower().str(12),pi.upper().str(12),flush=True)

if __name__=='__main__':
    ctx.prec=192
    main(Path(sys.argv[1]))
