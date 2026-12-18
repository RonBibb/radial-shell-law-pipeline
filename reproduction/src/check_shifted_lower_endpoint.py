"""Verify the attained smallest mass for the exact .85/.89/.98 record.

An inner soft chord fixes the middle slope. A mixture of two causal profiles
matches the outer elapsed time with this slope. An inward material switch
matches the absolute first-mark time through a simple turning point.
"""
from flint import arb
from check_shifted_soft_cut import soft_time
from missed_join_witness import (M, mass, outer,mid,inner, w0, original_state,
                                endpoint_density, dual, square, divroot)
from missed_join_finite import outer_constraints, core_time, quad

def arithmetic():
    target,sref=outer_constraints(mass,[arb(0)]*4,check=True)
    reference_first,_=core_time(mass,sref,w0,arb('.712').union(arb('.715')))
    lower,upper=arb('.0231091539'),arb('.0231091540')
    f_lower,f_upper=soft_time(lower)-target[2],soft_time(upper)-target[2]
    assert f_lower<0<f_upper
    m=lower.union(upper)
    # Guarantee the continuity of the inner soft-chord residual at this mass bracket.
    assert soft_time(m).is_finite()
    print('m bracket, lower and upper mixed-cell signed time errors:',
          lower.str(12),upper.str(12),f_lower.str(8),f_upper.str(8))
    radii=[outer,mid,inner]
    ro=[endpoint_density(r,original_state(r)[0],m) for r in radii]
    na,nb,nc=[1/square(r) for r in radii]
    # This chord fixes both the derivative and the enthalpy at the .85 and .89 nodes.
    slope=(ro[2]-ro[1])/(nc-nb)
    delta=ro[1]-ro[0]
    t1=(nb-delta/slope)+divroot(square(nb-delta/slope)-square(na))
    t2=na+divroot(square(na)-square(nb)+2*nb*delta/slope)
    assert na<t2<t1<nb and slope>0
    split1,split2=1/divroot(t1),1/divroot(t2)
    starts=[outer,split2,split1]
    ends=[split2,split1,mid]

    def density(r,part,theta):
        n=1/square(r)
        if part<2:
            first=ro[0]+slope*(square(n)-square(na))/(2*t1)
        else:
            first=ro[1]+slope*(n-nb)
        if part<1:
            last=ro[0]+slope*t2*(n-na)/nb
        else:
            last=ro[1]+slope*(square(n)-square(nb))/(2*nb)
        return (1-theta)*first+theta*last

    def state(r,part,theta):
        den=density(r,part,theta)
        en=den*square(r)
        boost=(M-m)/en-en/(2*r)
        f=1-2*M/r
        return den,boost,f,square(boost)-f

    def flight(theta):
        value=arb(0)
        for j,(start,end) in enumerate(zip(starts,ends)):
            def kernel(s):
                r=end+(start-end)*s
                _,b,f,q=state(r,j,theta)
                return dual((start-end)*b/(f*divroot(q)))
            value+=quad(kernel,32,10,'v')
        return value

    # A narrow convex-mixing bracket proves both a time match and strict
    # launch pressure. It avoids requiring the two unmixed laws at launch.
    theta_left,theta_right=arb('.80'),arb('.81')
    left,right=flight(theta_left)-target[3],flight(theta_right)-target[3]
    assert left<0<right
    theta=theta_left.union(theta_right)
    # Centered form avoids overestimating the pressure range from repeated theta.
    endpoint_slope=slope*na/t1+theta*(slope*t2/nb-slope*na/t1)
    outer_h=na*endpoint_slope
    ratio=outer_h/ro[0]-1
    assert 0<ratio<1
    # Enclose the homogeneous family over every radial subinterval at the theta bracket.
    for j,(start,end) in enumerate(zip(starts,ends)):
        for k in range(192):
            r=end+(start-end)*(arb(k)/192).union(arb(k+1)/192)
            d,b,f,q=state(r,j,theta)
            assert d>0 and b>0 and f>0 and q>0
    # Outside the highest mark use c=0. This also preserves the positive outer pressure.
    for k in range(96):
        r=outer+(1-outer)*(arb(k)/96).union(arb(k+1)/96)
        den=ro[0]+outer_h*(square(outer/r)-1)
        energy=den*square(r); b=(M-m)/energy-energy/(2*r); f=1-2*M/r
        assert 0<outer_h-ro[0]<den and b>0 and f>0 and square(b)>f
    print('middle material derivative and two outer switch radii:',slope.str(12),
          split1.str(12),split2.str(12))
    print('outer mixing bracket, left and right time errors, outer p/sigma:',
          theta_left.str(4),theta_right.str(4),left.str(8),right.str(8),ratio.str(8))

    # At an inner soft-chord match the density/pressure are shared at R=.85.
    inner_state=(ro[2],nc*slope)
    wl,wr=arb('.79536'),arb('.795365')
    guess=arb('.6857').union(arb('.6861'))
    tl,_=core_time(m,inner_state,wl,guess)
    tr,_=core_time(m,inner_state,wr,guess)
    assert tl>reference_first>tr
    _,turn=core_time(m,inner_state,wl.union(wr),guess)
    print('inner switch and turn, innermost half-duration sign residuals:',
          wl.union(wr).str(8),turn.str(8),(tl-reference_first).str(8),
          (tr-reference_first).str(8))
    print('PASS attained soft-chord lower endpoint with complete excursion, positive pressure and dominant energy.')

if __name__=='__main__':
    arithmetic()
