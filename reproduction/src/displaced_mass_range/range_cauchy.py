"""Parameter-slab Krawczyk continuation using checked analyticity of the regular cells.

Core matching is checked separately. All seeds are proposals. For each real
mass offset slab, interpolate the residual at the polynomial predictor and the
Jacobian throughout the small error box. Cauchy's inequality bounds the real
Taylor remainder in the interpolation formula. The variable x is a fixed
material perturbation at every interpolation node before taking the hull.
"""
import json,sys,math
from pathlib import Path
from flint import arb,arb_mat,acb
from missed_join_finite import (outer_constraints,jacobian,mass,M,inner,mid,outer,
                                original_state,one,z0)
# Work from the exact decimal proposal file. Change of basis is done with Arb.
cs=json.loads(Path(__file__).with_name('continuation_seeds.json').read_text(),parse_float=str)
def power_coeffs():
    n=len(cs)
    polys=[[arb(1)],[arb(0),arb(1)]]
    for k in range(2,n):
        old=polys[-2]+[arb(0),arb(0)]
        new=[arb(0)]+[2*z for z in polys[-1]]
        polys.append([a-b for a,b in zip(new,old)])
    return [[sum(arb(str(cs[i][j]))*polys[i][k] for i in range(k,n)) for k in range(n)] for j in range(5)]
POW=power_coeffs()
def local_coeffs(c):
    u=40*c-1
    powers=[arb(1)]
    for _ in range(len(POW[0])): powers.append(powers[-1]*u)
    return [[40**j*sum(a[k]*math.comb(k,j)*powers[k-j] for k in range(j,len(a))) for j in range(len(a))] for a in POW]
def polyval(a,t):
    val=a[-1]
    for coeff in a[-2::-1]:val=val*t+coeff
    return val
def pn(params,dt):
    return [polyval(a,dt) for a in params]

def circle_majorant(c,r,R,rx,p,ns=48):
    re=c+arb(0,(r+R).upper())
    t=acb(arb(0,(r+R).upper()),arb(0,R.upper()))
    eta=acb(re,arb(0,R.upper()))
    params=[v+acb(arb(0,rx.upper()),arb(0,rx.upper())) for v in pn(p,t)[:4]]
    z=z0+params[0];g=M-mass+eta
    def den(rad,bo):
        rad=acb(rad);arg=bo*bo+2*g/rad
        assert arg.real>0
        return 2*g/(rad*rad*(arg.sqrt()+bo))
    h=original_state(outer)[2]+params[1];rho=den(outer,original_state(outer)[0])
    durations=[arb(0),arb(0)]
    densres=[]
    intervals=[(outer,arb('.95'),one,1),(arb('.95'),arb('.92'),1-params[2],1),
              (arb('.92'),mid,1-params[3],1),(mid,z,one,0),(z,inner,arb(0),0)]
    for j,(a,b,cp,k) in enumerate(intervals):
        a,b,cp=map(acb,(a,b,cp))
        def state(s):
            rr=a/s
            assert rr.real>0 and (1+cp).real>0
            fac=((2+2*cp)*rr.log()).exp()
            return rho+h*(fac-1)/(1+cp),h*fac
        maxpiece=arb(0)
        for i in range(ns):
            v=(arb(i)/ns).union(arb(i+1)/ns)
            rad=b+(a-b)*v
            d,_=state(rad)
            e=rad*rad*d;f=1-2*M/rad
            assert e.real>0 and f.real>0
            B=g/e-e/(2*rad);q=B*B-f
            assert q.real>0
            integrand=(a-b)*B/(f*q.sqrt())
            magnitude=abs(integrand).upper()
            assert magnitude.is_finite()
            maxpiece+=magnitude/ns
        durations[k]+=maxpiece
        rho,h=state(b)
        if j in (2,4):densres.append(abs(rho-den(b,original_state(mid if j==2 else inner)[0])).upper())
    return max(v.upper() for v in densres+durations)

I=arb_mat([[int(i==j) for j in range(4)] for i in range(4)])
TARGET=outer_constraints(mass,[arb(0)]*4)[0]
TMAX=max(abs(x).upper() for x in TARGET)
def matnorm(A):return max(sum(abs(A[i,j]).upper() for j in range(A.ncols())).upper() for i in range(A.nrows()))
def colnorm(A):return max(abs(x).upper() for x in A)

def interpolation_geometry(n):
    # Chebyshev nodes on [-1,1]. Bound the absolute node polynomial
    # and the Lebesgue function over every one of 256 closed covering intervals.
    x=[(arb.pi()*(2*j+1)/(2*n+2)).cos() for j in range(n+1)]
    prodmax=arb(0);leb=arb(0)
    for idx in range(256):
        u=(arb(idx)/128-1).union(arb(idx+1)/128-1)
        prod=one
        for v in x:prod*=u-v
        prodmax=max(prodmax,abs(prod).upper())
        rows=[]
        for j,v in enumerate(x):
            val=one
            for k,w in enumerate(x):
                if k!=j:val*=(u-w)/(v-w)
            rows.append(abs(val).upper())
        leb=max(leb,sum(rows).upper())
    return x,prodmax,leb

def certify(c,r,n,R,rx,err,verbose=True,sample_cache=None):
    p=local_coeffs(c)
    cX=pn(p,arb(0))[:4]
    J=jacobian(mass-c,cX)
    P=arb_mat([[J[i,j].mid() for j in range(4)] for i in range(4)]).inv()
    edge=pn(p,r)[:4]
    EJ=jacobian(mass-c-r,edge)
    E=arb_mat([[EJ[i,k].mid() for k in range(4)] for i in range(4)]).inv()
    slope=(E-P)/r
    nn=matnorm(P)+2*(r+R)*matnorm(slope)
    nodes,prod,leb=GEOM[n]
    mag=circle_majorant(c,r,R,rx+err,p)
    # Cauchy in the one complex x_k direction of radius rx bounds F_x first;
    # applying the real interpolation remainder in eta then bounds the Jacobian.
    trunc=prod*(r/R)**(n+1)
    rem_f=nn*(mag+TMAX)*trunc
    rem_j=(4*nn*mag/rx+1)*trunc
    res=arb(0);ctr=arb(0)
    for node in nodes:
        offset=c+r*node
        x=pn(p,r*node)[:4]
        # Bounds valid for arbitrary fixed, real box perturbations at all nodes.
        xx=[a+arb(0,err.upper()) for a in x]
        f,_=outer_constraints(mass-offset,x)
        residual=arb_mat([[a-b] for a,b in zip(f,TARGET)])
        res=max(res,colnorm((P+slope*(r*node))*residual))
        ctr=max(ctr,matnorm(I-(P+slope*(r*node))*jacobian(mass-offset,xx)))
    norm=leb*ctr+rem_j
    image=leb*res+rem_f+norm*err
    if verbose:print('center, halfwidth, degree, complex radius, x-Cauchy radius, tube radius, analytic integrand total, Lebesgue, trunc f, trunc J, contraction, image radius:',*(float(v) for v in (c,r,n,R,rx,err,mag,leb,rem_f,rem_j,norm,image)),flush=True)
    return norm<1 and image<err

GEOM={}
if __name__=='__main__':
    n=int(sys.argv[3]);GEOM[n]=interpolation_geometry(n)
    c,r,R,rx,er=map(arb,[sys.argv[i] for i in (1,2,4,5,6)])
    print('pass',certify(c,r,n,R,rx,er))
