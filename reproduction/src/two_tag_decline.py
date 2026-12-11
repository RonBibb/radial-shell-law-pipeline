"""Sharp two-tag lower bound on any inward decline of the unknown causal derivative."""
import math,sys,json
from scipy.optimize import brentq,minimize_scalar
from flint import arb as F
from kinetic_certificate import one,e0,u
from sector_inverse import dens_from_g,fit

def K(z,t):
    return ((z*t).exp()-1)/z

def switch_at(k,d,L,S):
    beta=max(F(0),k-d)
    def val(t):return K(1+k,t)+((1+k)*t).exp()*K(1+beta,L-t)
    lo,hi=F(0),L
    if val(hi)<S:return hi
    if val(lo)>S:return lo
    for _ in range(80):
        t=(lo+hi)/2;v=val(t)
        if v>S:hi=t
        elif v<S:lo=t
        else:break
    return lo.union(hi)

def approx(w,L,D,S,S2):
    def K(a,t):return math.expm1(a*t)/a
    def opt(d):
        def v(k):
            beta=max(0,k-d)
            if k-beta<1e-15:return S+math.exp((1+beta)*L)*K(1+beta,D)
            def f(t):return K(1+k,t)+math.exp((1+k)*t)*K(1+beta,L-t)-S
            if f(0)>=0:t=0.
            elif f(L)<=0:t=L
            else:t=brentq(f,0,L,xtol=1e-13)
            return S+math.exp((1+beta)*L+(k-beta)*t)*K(1+beta,D)
        hi=min(1.,w+d)
        if hi==w:return v(w),w
        a=minimize_scalar(v,bounds=(w,hi),method='bounded',options={'xatol':1e-14})
        return min((a.fun,a.x),(v(w),w),(v(hi),hi))
    d=brentq(lambda d:opt(d)[0]-S2,0,1,xtol=1e-13)
    return d,opt(d)[1]

def exclude(d,w,L,D,S,S2):
    # The fitted switch time decreases with both bounding slopes, so evaluating
    # the switch at the interval's right endpoint lower-bounds its duration.
    low=w.lower();hi=min(one,(w+d).upper())
    todo=[(low,hi)];seen=0
    while todo:
        a,b=todo.pop();seen+=1
        assert seen<150000,(d,seen)
        beta=max(F(0),a-d)
        t=switch_at(b,d,L,S)
        lb=S+((1+beta)*L+min(a,d)*t.lower()).exp()*K(1+beta,D)
        if lb>S2:continue
        assert b-a>F('1e-13'),(a,b,lb,S2)
        z=(a+b)/2;todo.extend(((a,z),(z,b)))
    return seen

def witness(k,d,L,D,S,S2):
    beta=max(F(0),k-d);t=switch_at(k,d,L,S)
    assert F(0)<t<L
    q=S+((1+beta)*L+(k-beta)*t).exp()*K(1+beta,D)
    assert q<S2
    return beta,t,q

def main(file,epslist):
    raw=json.load(open(file));r1,r2=map(F,raw['r']);g1,g2=map(F,raw['g'])
    m,M=F(raw['m']),F(raw['M']);L=2*(1/r1).log();D=2*(r1/r2).log()
    h0=e0*(1+u/2)
    for eps in epslist:
        e=F(eps)
        # Positive uncertainty denotes an observed rectangle; use its attainable
        # lowest first density and greatest second density for the minimal drawdown.
        s1=dens_from_g(r1,g1-e,m,M);s2=dens_from_g(r2,g2+e,m,M)
        S=(s1-e0)/h0;S2=(s2-e0)/h0;w=fit(r1,s1)
        cst=K(1+w,L+D)
        if cst<=S2:
            print('no positive decline established by lower edge at error',eps);continue
        assert cst>S2
        dd,kk=approx(*map(float,(w,L,D,S,S2)))
        dlo=F(str(dd*.9998));dhi=F(str(dd*1.0002))
        seen=exclude(dlo,w,L,D,S,S2)
        # Re-optimize a feasible upper witness by using the interior minimizer of the proposed center.
        k=F(str(kk));assert w<k<min(one,w+dhi)
        beta,t,q=witness(k,dhi,L,D,S,S2)
        print('line eps, rigorously bracketed minimum decline, intervals excluded, attaining-side trial alpha beta switch length',
              eps,dlo.str(12),dhi.str(12),seen,k.str(12),beta.str(12),t.str(14))
    print('PASS directed global exclusion and feasible single-switch upper witness')
if __name__=='__main__':main(sys.argv[1],sys.argv[2:])
