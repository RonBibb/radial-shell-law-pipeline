"""Two transparent, causal static preparations with exactly the same reflected line and one pressure marker."""
from flint import arb as F, arb_series as Series, ctx
ctx.prec = 210
ctx.cap = 6
one = F(1)
M, omega, y = F('.1'), F('.2'), F('.001')
b = one + y
b_s = (1-2*M).sqrt()
speed_ratio = 2*b_s/(1+b_s)
amp = y*(1+(omega*speed_ratio/2)**2).sqrt()

def Q(r):
    return omega**2*(amp**2-(r-1)**2)

def bp(r,m):
    return (1-2*m/r+Q(r)).sqrt()

def law(r,m):
    return r*(bp(r,m)-bp(r,M))

def jet(x):
    return Series([x,one],prec=4)

def check(m):
    B, bm = bp(b,M), bp(b,m)
    ej = law(jet(b),m); e, ep = ej[0],ej[1]
    u = -b*ep/e
    z = e/b
    prod = 1/(1+2*u)
    ai,bo = ((4*prod+z*z).sqrt()+z)/2, ((4*prod+z*z).sqrt()-z)/2
    m0, M0 = b*(1-ai*ai)/2, b*(1-bo*bo)/2
    delta, d = M-M0, bo-B
    eta=b*b*(d*d-Q(b))/(delta*delta)
    mu = delta*eta.sqrt()
    closure = m-m0-ai/bo*delta-(ai/bo-1)*delta**2*eta/(2*b)
    assert closure.contains(0) and closure.rad()<F('1e-44')
    assert 0<m0<m<M and m0<M0<M and 0<eta<1 and delta>0 and d>0
    rj=jet(b); z0=m0+ej*(1-2*m0/rj).sqrt()-ej**2/(2*rj)
    assert z0[0].overlaps(M0) and z0[1].contains(0) and z0[2]>0
    guards=[]
    for i in range(512):
        r=(1-amp+2*amp*i/512).union(1-amp+2*amp*(i+1)/512)
        R=jet(r); E=law(R,m); E0,Er,Err=E[0],E[1],2*E[2]
        c=(Er-r*Err)/(2*(Er-2*E0/r))
        rho=E0/r**2; p=-Er/(2*r)
        dust=(m-m0)/mu-mu/(2*r)
        levels=[c,1-c,rho-abs(p),bp(r,M),dust-bp(r,m)]
        assert all(x>0 for x in levels),(i,levels)
        guards=[min(a,b_.lower()) for a,b_ in zip(guards,levels)] if guards else [x.lower() for x in levels]
    print('interior and pre masses, delta, eta, static curvature',*[a.str(12) for a in (m,m0,M0,delta,eta,2*z0[2])])
    print('minimum c, 1-c, 4pi(DEC), ordinary exterior root, dust lead',*[a.str(9) for a in guards])
    return -ep/b

def main():
    mstar=omega**2*y*b*b
    m1=mstar*(1+F('.001'))
    B=bp(b,M); K=b*bp(jet(b),M)[1]
    e1=law(b,m1); x1=e1/b
    pi=x1*(K-x1/2)/(B+x1)
    x2=2*pi*B/x1
    m2=M-b*x2*(B+x2/2)
    assert 0<m2<mstar<m1<M and x1<x2
    p1=check(m1); p2=check(m2)
    assert pi.overlaps(p1*b) and pi.overlaps(p2*b) and (p1-p2).rad()<F('1e-45')
    print('physical radial interval, launch radius, same 8pi pressure', (1-amp).str(15),(1+amp).str(15),b.str(12),p1.str(20))
    print('strict difference in interior masses and launch densities 4pi(sigma2-sigma1)',(m1-m2).str(12),((x2-x1)/b).str(12))
    print('PASS equal entire reflected trajectory and passive line by construction, equal positive launch pressure, distinct causal laws and physical transparent preparations')

if __name__=='__main__': main()
