"""Strictly causal line aliases with unknown emitter frequency, using rigorous scalar ODE enclosures."""
import sys
from flint import arb as F,arb_series as S,ctx
from kinetic_certificate import e0,u,one,a0,b0,m0,M0
from flux_cover import cells
ctx.prec=192
ctx.cap=10
d=F('.17');eta=one
M=M0+d;m=m0+(a0/b0)*d+(a0/b0-1)*d**2*eta/2
gamma=F('.65');h0=e0*(1+u/2)

def reference(R):
    E=R*R*(e0+h0*((1/(R*R))**(one+gamma)-1)/(one+gamma))
    bp=(M-m)/E-E/(2*R);f=1-2*M/R
    v=-(bp*bp-f).sqrt()
    g=f/(bp-v)
    return g,g*v,E

def mass(k):
    R=S([one,one],prec=3)
    g,dR,_=reference(R)
    G=k*g[0];chirp=g[1]*dR[0]/g[0]
    newM=(u*(1+G*G)/2+(u+F('.5'))*e0*G-chirp)/(1+u)
    bp=(G*G+1-2*newM)/(2*G)
    return newM,newM-e0*(bp+e0/2)

def jets(x,y,k,mo,order):
    X=S([x,one],prec=order+1)
    g,vel,_=reference(X)
    yco=[y]
    for i in range(order):
        Y=S(yco,prec=order+1)
        f=((k*g)**2-1+2*mo/Y)/(2*vel)
        yco.append(f[i]/(i+1))
    return X,S(yco,prec=order+1),g

def material(x,y,k,mo,mi,order=2):
    X,Y,g=jets(x,y,k,mo,order)
    G=k*g;f=1-2*mo/Y
    bp=(G**2+f)/(2*G)
    gap=mo-mi
    bm=(bp**2+2*gap/Y).sqrt()
    E=2*gap/(bm+bp)
    ep=E.derivative()/Y.derivative()
    epp=ep.derivative()/Y.derivative()
    cs=(Y*Y*epp-Y*ep)/(2*(2*E-Y*ep))
    return E[0],ep[0],cs,bp[0],bm[0]

def run(ktext,N):
    k=F(ktext);mo,mi=mass(k)
    delta=mo-M0;et=2*(mi-m0-(a0/b0)*delta)/((a0/b0-1)*delta**2)
    assert F('.16')<delta<F('.175') and 0<et<F(100)/81
    mu=delta*et.sqrt()
    x=one;y=one;step=-F('.12')/N
    e,ep,c,_,_=material(x,y,k,mo,mi)
    assert e.contains(e0) and ep.contains(-u*e0) and c[0]>F('.1')
    sm=F(1);cmx=F(0);guard=F(1)
    for i in range(N):
        X=x.union(x+step)
        # Bootstrap an a priori interval with Y' in (0,2), using a strict bound
        # validated on the complete proposed state tube (including the initial interval).
        Y=y.union(y+2*step)
        g,vel,_=reference(X)
        rhs=((k*g)**2-1+2*mo/Y)/(2*vel)
        assert rhs>0 and rhs<2,(i,rhs)
        e,ep,wide,bp,bm=material(X,Y,k,mo,mi,5)
        _,_,local_c,_,_=material(x,y,k,mo,mi,4)
        dx=F(0).union(step)
        c=((wide[3]*dx+local_c[2])*dx+local_c[1])*dx+local_c[0]
        dust=(mi-m0)/mu-mu/(2*Y)-bm
        assert bp>0 and dust>0 and c>0 and c<1,(i,c,dust)
        sm=min(sm,c.lower());cmx=max(cmx,c.upper());guard=min(guard,dust.lower())
        _,local,_=jets(x,y,k,mo,4)
        _,whole,_=jets(X,Y,k,mo,5)
        val=whole[5]
        for degree in range(4,-1,-1):val=val*step+local[degree]
        x=x+step;y=val
    E,ep,c,_,_=material(x,y,k,mo,mi)
    c=c[0]
    assert y.rad()<F('1e-10') and not c.contains(gamma),(y,c)
    print('k, physical delta eta, reconstructed M,m',ktext,delta.str(13),et.str(13),mo.str(13),mi.str(13))
    print('entire shallow segment, min and max sound speed squared, dust lead',sm.str(8),cmx.str(8),guard.str(8))
    print('reference endpoint R, alternative endpoint R at same receiver time, terminal sound speed squared',x.str(9),y.str(14),c.str(14))
    assert y>x if k>one else y<x
    print('PASS distinct causal bulk and material, identical measured line with reciprocal rest calibration')
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]))
