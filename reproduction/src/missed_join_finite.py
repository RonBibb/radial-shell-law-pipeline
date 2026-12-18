"""Verify a finite same-data mass difference for three off-transition pairs.

Requires python-flint and the companion missed_join_witness.py. The proposed
decimal center is a search aid. Acceptance uses an interval root enclosure,
regular flight checks and two opposite signs for the innermost half-duration.
"""
from flint import arb,arb_mat,arb_series,ctx
from missed_join_witness import (Dual,dual,advance,original_state,endpoint_density,
    square,fourth,divroot,coeff,M,mass,outer,mid,inner,z0,w0)

ctx.prec=180
ctx.cap=15
one=arb(1)
shift=arb('.05')
center=list(map(arb,['0.0026284117608367575','0.06244708172584346',
                    '0.15727551876154874','0.052743708784205326']))
w_candidate=arb('.8221824660150197')

def quad(fun,n,order,component):
    total=arb(0)
    step=one/n
    for i in range(n):
        center=(i+arb('.5'))*step
        point=getattr(fun(arb_series([center,1],prec=order+1)),component)
        slab=getattr(fun(arb_series([center+arb(0,(step/2).upper()),1],prec=order+1)),component)
        val=sum(coeff(point,j)*(step/2)**j/(j+1) for j in range(0,order,2))
        rem=abs(coeff(slab,order))*(step/2)**order/(order+1)
        assert val.is_finite() and rem.is_finite(), (n,order,i)
        total+=step*(val+arb(0,rem.upper()))
    return total

def bands(x):
    dz,dh,a,b=x
    z=z0+dz
    return [(outer,arb('.95'),Dual(one),1),
            (arb('.95'),arb('.92'),1-a,1),
            (arb('.92'),mid,1-b,1),(mid,z,Dual(one),0),(z,inner,Dual(arb(0)),0)]

def outer_constraints(m,X,column=None,check=False):
    x=[Dual(v,int(k==column)) for k,v in enumerate(X)]
    if check:
        assert min(X[2:])>=0 and max(X[2:])<1 and inner<z0+X[0]<mid
    rho=dual(endpoint_density(outer,original_state(outer)[0],m))
    h=original_state(outer)[2]+x[1]
    times=[arb(0),arb(0)]
    ends=[]
    comp='v' if column is None else 'd'
    for k,(a,b,c,cell) in enumerate(bands(x)):
        def kernel(t):
            r=dual(b)+(dual(a)-b)*t
            d,hh=advance(a,r,c,rho,h)
            E=d*square(r)
            B=(M-m)/E-E/(2*r);f=1-2*M/r
            return (dual(a)-b)*B/(f*divroot(square(B)-f))
        times[cell]+=quad(kernel,32,12 if column is None else 6,comp)
        if check:
            for j in range(48):
                t=(arb(j)/48).union(arb(j+1)/48)
                r=dual(b)+(dual(a)-b)*t
                d,hh=advance(a,r,c,rho,h)
                E=d*square(r)
                B=(M-m)/E-E/(2*r)
                assert d.v>0 and hh.v>0 and B.v>0 and square(B.v)>1-2*M/r.v
        rho,h=advance(a,b,c,rho,h)
        if k in (2,4):
            r=mid if k==2 else inner
            ends.append(getattr(rho-endpoint_density(r,original_state(r)[0],m),comp))
    return ends+times,(rho.v,h.v)

def jacobian(m,X):
    cols=[outer_constraints(m,X,k)[0] for k in range(4)]
    return arb_mat([[cols[j][i] for j in range(4)] for i in range(4)])

def refine_outer(target):
    m=mass-shift
    x=[b.mid() for b in center]
    for _ in range(3):
        F,_=outer_constraints(m,x)
        res=arb_mat([[v-u] for v,u in zip(F,target)])
        jac=jacobian(m,x)
        step=jac.solve(res)
        x=[(a-step[i,0]).mid() for i,a in enumerate(x)]
    rad=arb('5e-13')
    X=[a+arb(0,rad.upper()) for a in x]
    J=jacobian(m,X); midJ=arb_mat([[J[i,j].mid() for j in range(4)] for i in range(4)])
    inv=midJ.inv()
    ident=arb_mat([[int(i==j) for j in range(4)] for i in range(4)])
    corr=ident-inv*J
    norm=max(sum(abs(corr[i,j]).upper() for j in range(4)) for i in range(4))
    F,_=outer_constraints(m,x)
    res=arb_mat([[v-u] for v,u in zip(F,target)])
    disp=inv*res
    assert norm<1
    image=max(abs(disp[i,0]).upper() for i in range(4))+norm*rad
    print('outer root radius, Krawczyk image radius, contraction norm:',
          rad.str(5),image.str(7),norm.str(7),flush=True)
    assert image < rad
    _,state=outer_constraints(m,X,check=True)
    print('candidate z shift, outer enthalpy shift, stiff-slope reductions:',
          *(v.str(15) for v in X),flush=True)
    return state,X

def core_time(m,state,w,guess):
    gap=M-m
    rho,h=state
    rw,hw=advance(inner,w,arb(0),rho,h)
    aa=rw.v-hw.v/2
    bb=hw.v*fourth(w)/2
    def E(r):return aa*square(r)+bb/square(r)
    def B(r):
        e=E(r)
        return gap/e-e/(2*r)
    def Q(r):return square(B(r))-1+2*M/r
    t=guess
    assert Q(t.lower())<0<Q(t.upper())
    for _ in range(12):
        d=Q(arb_series([t,1],prec=2))[1]
        assert d>0
        t=t.intersection(t.mid()-Q(t.mid())/d)
    def inside(u):
        r=t+(w-t)*square(u)
        er,et=E(r),E(t)
        e_div=(r+t)*(aa-bb/(square(r)*square(t)))
        b_div=-gap*e_div/(er*et)-(t*e_div-et)/(2*r*t)
        q_div=(B(r)+B(t))*b_div-2*M/(r*t)
        return dual(2*(w-t).sqrt()*B(r)/((1-2*M/r)*divroot(q_div)))
    def outside(u):
        r=w+(inner-w)*u
        density,_=advance(inner,r,arb(0),rho,h)
        e=density*square(r)
        b=gap/e-e/(2*r)
        f=1-2*M/r
        return (inner-w)*b/(f*divroot(square(b)-f))
    total=quad(inside,48,12,'v')+quad(outside,24,12,'v')
    # The quadrature checked positive q_div for the entire core range;
    # additionally check positive ordinary branch, energy and enthalpy.
    assert aa.is_finite() and bb>0 and w>t and t>2*M
    for j in range(64):
        interval=(arb(j)/64).union(arb(j+1)/64)
        R=t+(w-t)*interval
        assert E(R)>0 and B(R)>0
        rr=w+(inner-w)*interval
        d,eh=advance(inner,rr,arb(0),rho,h)
        e=d.v*rr*rr
        assert d.v>0 and eh.v>0 and (gap/e-e/(2*rr))>0
    return total,t

def verify():
    zero=[arb(0)]*4
    target,s0=outer_constraints(mass,zero,check=True)
    t0,_=core_time(mass,s0,w0,arb('.712').union(arb('.715')))
    state,X=refine_outer(target)
    m=mass-shift
    # Enclose the inner half-duration on both sides for every outer root
    # in X. On the entire w bracket the regularity checks justify continuity.
    guard=arb('.0000005')
    wl,wr=w_candidate-guard,w_candidate+guard
    guess=arb('.7007').union(arb('.7009'))
    tl,_=core_time(m,state,wl,guess)
    tr,_=core_time(m,state,wr,guess)
    print('first-mark half-duration sign residuals:',(tl-t0).str(7),(tr-t0).str(7),flush=True)
    assert tl>t0>tr or tr>t0>tl
    _,t=core_time(m,state,wl.union(wr),guess)
    # The exterior excursion may also be followed up to the common unit
    # launch radius; use the constant stiff continuation beyond R=.98.
    B0=original_state(outer)[0]
    dens=endpoint_density(outer,B0,m);hh=original_state(outer)[2]+X[1]
    for j in range(64):
        r=outer+(1-outer)*(arb(j)/64).union(arb(j+1)/64)
        d,enthalpy=advance(outer,r,one,dens,hh)
        e=d.v*r*r
        b=(M-m)/e-e/(2*r)
        assert d.v>0 and enthalpy.v>0 and b>0 and square(b)>1-2*M/r
    print('reference and rival interior mass, mass separation, candidate simple turn:',
          mass.str(17),m.str(17),shift.str(8),t.str(10),flush=True)
    print('PASS matching fixed-radius exact radial observations at R=.85,.89,.98, independent causal limits and ordinary reflected orbit')
if __name__=='__main__': verify()
