"""Enclose launch pressure from the finite-witness outer-enthalpy certificate."""
from flint import arb, ctx

ctx.prec=160
r=arb('.98'); M=arb('.25')
u,v=arb('.98').sqrt(),arb('.8').sqrt()
imp=arb('.15')
m=arb('.01')+u/v*imp+(u/v-1)*imp**2/2
d=u-v
h=d*(1+(1/(u*v)-1)/4)
douter=d+h*(1/r**4-1)/2
houter=h/r**4
E=douter*r**2
B=(M-m)/E-E/(2*r)
# This contains the full reported certified box in the second coordinate.
dh=arb('.062447081726')+arb(0,arb('7e-13').upper())
for tag,mm,hh in [('reference',m,houter),('rival',m-arb('.05'),houter+dh)]:
    dd=2*(M-mm)/(r*r*((B*B+2*(M-mm)/r).sqrt()+B))
    launch_d=dd+hh*(r**4-1)/2
    launch_h=hh*r**4
    p=launch_h-launch_d
    assert 0<p<launch_d
    print(tag,'4πσ',launch_d.str(14),'4πp',p.str(14),'p/σ',(p/launch_d).str(14))
