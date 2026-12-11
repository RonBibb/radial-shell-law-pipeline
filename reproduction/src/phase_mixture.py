"""Check the equilibrium common-tangent material against the independently propagated fixture."""
from flint import arb
from causal_tags_forward import state, switch, last
from kinetic_certificate import e0, u

n1, n2 = 1/switch**2, 1/last**2
mu = e0*(1+u/2)*n1
pstar = mu*n1 - (e0 + e0*(1+u/2)*(n1**2-1)/2)
coeff = [(mu*n/2-pstar, mu/(2*n)) for n in (n1,n2)]
assert mu>0 and pstar>0 and all(a>0 and b>0 for a,b in coeff)
for left,right,piece in [(arb(1),n1,0),(n1,n2,1),(n2,1/arb('.714')**2,2)]:
    for j in range(42):
        n = left+(right-left)*j/41
        if piece==1:
            fraction = (n-n1)/(n2-n1)
            rho1 = coeff[0][0]+coeff[0][1]*n1**2
            rho2 = coeff[1][0]+coeff[1][1]*n2**2
            rho = (1-fraction)*rho1+fraction*rho2
            potential = mu
        else:
            a,b = coeff[0 if piece==0 else 1]
            rho = a+b*n*n
            potential = 2*b*n
        p = n*potential-rho
        dual = [potential**2/(4*b)-a for a,b in coeff]
        active = dual[0 if piece==0 else 1]
        assert (p-active).contains(0)
        if 0<j<41 and piece!=1:
            assert active>dual[1 if piece==0 else 0]
        if piece==1:
            assert (p-pstar).contains(0) and (dual[0]-dual[1]).contains(0)
        d,h = state(1/n.sqrt(),piece)
        assert abs(d-rho)<arb('1e-40') and abs(h-d-p)<arb('1e-40')
print('mu*, 4pi p*, (a_i,b_i)',mu,pstar,coeff)
print('PASS 126 states on both pure branches and in coexistence; common chemical potential, pressure, density, Legendre selector')
