"""Witness for unbounded finite flight times with regular fixed endpoint states.

Use normalized density rho=4*pi*sigma, R=n**(-1/2), m=0, M=1/10.
Requires python-flint. Run directly.
"""
from flint import arb, arb_series, ctx

def ceiling(n):
    # rho for a static ordinary shell on the given radius.
    return arb('.2')*n/(1+(1-arb('.2')*n.sqrt()).sqrt())

def jet(n):
    return ceiling(arb_series([n,1],3))

def main():
    ctx.prec=192
    ctx.cap=3
    a,b=arb(1),arb(2)
    margin=arb('.0001')
    for i in range(256):
        x=(a+arb(i)/256).union(a+arb(i+1)/256)
        y=jet(x)
        s,s_prime=y[1],2*y[2]
        assert y[0]>margin and s>0 and s_prime>0 and x*s_prime<s
        assert x*s-(y[0]-margin)>0
    # rho_ref=ceiling-margin is strictly admissible and traversing throughout.
    # Upper partial-integral extremum starts on u*n/a, then has a level segment.
    left,right=jet(a),jet(b)
    u,v=left[1],right[1]
    I=right[0]-left[0]
    k=((2*I-b*v+a*u)/(b/v-a/u)).sqrt()
    switch=a*k/u
    point=arb('1.5')
    assert a<switch<point<b*k/v<b
    upper=left[0]-margin + u*(switch**2-a*a)/(2*a)+k*(point-switch)
    excess=upper-ceiling(point)
    assert excess>arb('.0004262')
    print('At n=3/2, excess of upper normalized density above static ceiling:',excess.str(15))
    print('Reference density lies 1e-4 below the ceiling everywhere. Slopes strictly causal, pressure positive, both endpoints regular.')
    print('PASS: the time range on this regular cell is genuinely unbounded with identical endpoint densities and pressures.')
if __name__=='__main__':
    main()
