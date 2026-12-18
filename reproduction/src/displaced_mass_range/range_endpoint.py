"""Endpoint positivity for the four-coordinate validated continuation.

The companion outer sweep establishes a unique actual root at each offset
in a tube about the same polynomial P, of radius 4e-10. At eta=0 it is the
known zero vector. This code bounds the derivative from the full, implicit
system at offsets smaller than 1e-8; beyond there the predictor itself
establishes the signs. Inputs are identical to those of the outer sweep.
"""
from flint import arb, arb_mat
from missed_join_finite import (Dual, dual, bands, advance, endpoint_density,
                               original_state, quad, square, divroot, jacobian,
                               M, mass, outer, mid, inner)
from range_cauchy import local_coeffs, pn, polyval

def system_derivative(m, x, direction):
    # Differentiate with dm/deta = -1 and prescribed material direction.
    m = Dual(m, -1)
    coords = [Dual(value, v) for value, v in zip(x, direction)]
    rho = endpoint_density(outer, original_state(outer)[0], m)
    h = original_state(outer)[2] + coords[1]
    ends = []
    times = [arb(0), arb(0)]
    for k, (r0, r1, slope, cell) in enumerate(bands(coords)):
        def kernel(t):
            r = dual(r1)+(dual(r0)-r1)*t
            dens, _ = advance(r0, r, slope, rho, h)
            energy = dens*square(r)
            boost = (M-m)/energy-energy/(2*r)
            lapse = 1-2*M/r
            return (dual(r0)-r1)*boost/(lapse*divroot(square(boost)-lapse))
        times[cell] += quad(kernel, 32, 6, 'd')
        rho, h = advance(r0, r1, slope, rho, h)
        if k in (2, 4):
            r = mid if k==2 else inner
            ends.append((rho-endpoint_density(r, original_state(r)[0], m)).d)
    return arb_mat([[s] for s in ends+times])

def verify():
    # Use an exact anchored real coordinate, eta, for the predictor.
    z = arb(0)
    p = local_coeffs(z)
    eta0 = arb('1e-8')
    tube = arb('4e-10')
    eta_box = z.union(eta0)
    x = [a + arb(0,tube.upper()) for a in pn(p,eta_box)[:4]]
    assert all(abs(a[0])<tube for a in p[:4]), 'initial root must lie in tube'
    # One fixed real preconditioner and candidate tangent direction suffice.
    j0 = jacobian(mass,[z]*4)
    P = arb_mat([[j0[i,k].mid() for k in range(4)] for i in range(4)]).inv()
    J = jacobian(mass-eta_box,x)
    I = arb_mat([[int(i==k) for k in range(4)] for i in range(4)])
    A = I-P*J
    q = max(sum(abs(A[i,j]).upper() for j in range(4)) for i in range(4))
    assert q < 1
    v = list(map(arb,['.05623689852','1.32393055376','3.34703487472','1.55833930817']))
    rhs = system_derivative(mass-eta_box,x,v)
    resid = max(abs(a).upper() for a in P*rhs)
    err = resid/(1-q)
    dv = [s+arb(0,err.upper()) for s in v]
    assert all(s>0 for s in dv[2:])
    print('0 to 1e-8: derivative contraction and tangent correction:',q.str(10),err.str(10))
    print('implicit slope-reduction derivatives:',*(s.str(15) for s in dv[2:]))
    # P(eta) = P(0)+eta*v(eta) exactly; interval-Horner on the whole first
    # parent slab. eta>=eta0 then defeats the fixed +-tube box and any
    # error in the approximate polynomial's constant.
    eta_first = arb('0.00005')
    full = z.union(eta_first)
    ratios = [polyval(co[1:],full) for co in p[2:4]]
    bounds = [co[0]+eta0*ratio-tube for co,ratio in zip(p[2:4],ratios)]
    assert all(r>0 for r in ratios)
    assert all(b>0 for b in bounds)
    print('1e-8 to 5e-5: lower bounds for the two actual slope reductions:',
          *(b.lower().str(12) for b in bounds))
    print('PASS positive reductions throughout the open first slab; both zero at eta=0')
    # Confirm the material bounds and switch ordering on every outer tube,
    # independently of the mass-slab adaptivity used for the flight residual.
    global_z, global_a, global_b = None,None,None
    for i in range(1000):
        lo,hi=arb(i)/20000, arb(i+1)/20000
        ctr=(lo+hi)/2; hw=(hi-lo)/2
        coords=[v+arb(0,tube.upper()) for v in
                pn(local_coeffs(ctr),arb(0,hw.upper()))[:4]]
        z,aa,bb=arb('.88')+coords[0],coords[2],coords[3]
        assert inner<z<mid and aa<1 and bb<1
        if i: assert aa>0 and bb>0
        global_z=z if global_z is None else global_z.union(z)
        global_a=aa if global_a is None else global_a.union(aa)
        global_b=bb if global_b is None else global_b.union(bb)
    print('all 1,000 slabs: outer switch and maximum reductions:',
          global_z.str(9),global_a.upper().str(9),global_b.upper().str(9))
    print('PASS 0≤dp/dσ≤1 for the actual outer solutions on all slabs')

if __name__=='__main__': verify()
