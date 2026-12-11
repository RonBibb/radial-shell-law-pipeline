"""Eliminate hidden enthalpies in two linear sweeps for sparse, exact tagged densities."""
import json
import sys
from pathlib import Path
from flint import arb as F, ctx
from kinetic_certificate import one,e0,u
from sector_inverse import dens_from_g
ctx.prec=240
h0=e0*(1+u/2)


class Impossible(Exception):
    pass


def extremum(a,b,upper):
    # Evaluate the min or max at lower and upper ends, never choose one
    # of two overlapping Arb balls on the basis of a Python comparison.
    f=max if upper else min
    return f(a.lower(),b.lower()).union(f(a.upper(),b.upper()))


def intersect(a,b):
    lo=extremum(a[0],b[0],True);hi=extremum(a[1],b[1],False)
    if lo>hi:raise Impossible('incompatible adjacent density and enthalpy intervals')
    return lo,hi


def sqrtpos(x):
    if x<0:raise Impossible('negative endpoint discriminant')
    return (x.lower().sqrt() if x.lower()>0 else F(0)).union(x.upper().sqrt())


def forward(h,D,q):
    if D<=0:raise Impossible('density must increase')
    q2=q*q
    lo,hi=intersect(h,(2*D/(q2-1),D/(q-1)))
    left=q2*hi-q*sqrtpos(hi*((q2-1)*hi-2*D))
    right=lo+D+sqrtpos((lo+D)**2-q2*lo*lo)
    return intersect((left,right),(D/(1-1/q),2*D/(1-1/q2)))


def backward(H,D,q):
    q2=q*q
    lo,hi=intersect(H,(D/(1-1/q),2*D/(1-1/q2)))
    left=hi-D-sqrtpos((hi-D)**2-hi*hi/q2)
    right=(lo+sqrtpos(lo*(2*q2*D-(q2-1)*lo)))/q2
    return intersect((left,right),(2*D/(q2-1),D/(q-1)))


def chain(x,qs):
    n=len(qs);fwd=[(one,one)]
    for i,q in enumerate(qs):
        fwd.append(forward(fwd[-1],x[i+1]-x[i],q))
    res=list(fwd)
    for i in range(n-1,-1,-1):
        # Restrict the reverse projection to forward-feasible nodes.
        res[i]=intersect(fwd[i],backward(res[i+1],x[i+1]-x[i],qs[i]))
    return res


def data(file,stride,eps=F(0)):
    raw=json.loads(Path(file).read_text());n=raw['N'];m,M=F(raw['m']),F(raw['M'])
    assert n%stride==0
    x=[];rs=[];bins=[]
    for i in range(0,n+1,stride):
        r=one-F(i)/(4*n);g=F(raw['data'][i])
        sig=dens_from_g(r,g,m,M)
        x.append((sig-e0)/h0);rs.append(r)
        lowsig=dens_from_g(r,g-eps,m,M);hisig=dens_from_g(r,g+eps,m,M)
        bins.append(((lowsig-e0)/h0,(hisig-e0)/h0))
    assert x[0].contains(0)
    x[0]=F(0);bins[0]=(F(0),F(0))
    return x,[(a/b)**2 for a,b in zip(rs,rs[1:])],bins


def run(folder,dest,strides):
    for f in sorted(Path(folder).glob('*_observed.json')):
        nm=f.name.split('_')[0];result={}
        for st in map(int,strides):
            x,qs,_=data(f,st);res=chain(x,qs);N=len(x)-1
            # Keep a directed enclosure of each bound separately.
            fields=[]
            for i,(a,b) in enumerate(res):
                fields.append([v.str(29) for v in (a-1-x[i],b-1-x[i])])
            widest=max((b-a).upper() for a,b in res)
            print('case, tags, terminal normalized pressure increment extrema, largest width',nm,N+1,*fields[-1],widest.str(8))
            result[str(st)]=fields
        with (Path(dest)/(nm+'_bands.json')).open('x') as ff:json.dump(result,ff)
    try:chain([F(0),F('.1'),F('.217')],[F('1.1')]*2)
    except Impossible:pass
    else:raise AssertionError('failed inconsistent intermediate tag control')
    print('PASS sparse two-sweep reconstruction and incompatibility control')
if __name__=='__main__':run(sys.argv[1],sys.argv[2],sys.argv[3:])
