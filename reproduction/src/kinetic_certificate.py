"""Directed comparisons for one prepared transparent impact. Units G=R0=1."""
from flint import arb as B, arb_series as Series, ctx

ctx.prec=160
ctx.cap=6
one=B(1)
m0,M0,delta=B('.01'),B('.1'),B('.168')
a0,b0=(1-2*m0).sqrt(),(1-2*M0).sqrt()
e0=a0-b0
u=(1/(a0*b0)-1)/2
A=e0*(2-u)/4
C=e0*(2+u)/4
m=m0+(a0/b0)*delta+(a0/b0-1)*delta**2/2
M=M0+delta
gap=M-m

def kinetic(r,upper):
    if upper: return e0*(1-u+u/r**2).sqrt()
    return e0*(1-u+u/r)
def stiff(r): return A*r*r+C/r**2
def speed(r,e): return (gap/e+e/(2*r))**2-1+2*m/r
def static(r,e,inner): return inner+e*(1-2*inner/r).sqrt()-e*e/(2*r)
def panel_integral(fn,lo,hi,panels):
    width=(hi-lo)/panels
    total=B(0)
    for i in range(panels):
        left=lo+i*width
        right=lo+(i+1)*width
        cell=left.union(right)
        derivatives=fn(Series([cell,one],prec=5))
        error=abs(width)**5*abs(derivatives[4])/120
        total+=width*(fn(left)+4*fn((left+right)/2)+fn(right))/6+B(0,error.upper())
    return total
def certify():
    print('u,L,rest mass',u,(u/(1-u)).sqrt(),e0*(1-u).sqrt())
    cs0=3*u/(2*(2+u))
    cs1=(4*u-u*u)/(2*(2+u))
    print('initial radial compressibility bounds',cs0,cs1)
    rj=Series([one,one],prec=3)
    for tag,fun in [('lower',lambda r:kinetic(r,False)),('upper',lambda r:kinetic(r,True)),('stiff',stiff)]:
        hj=static(rj,fun(rj),m0)
        curvature=2*hj[2]
        print("static value, first derivative, second derivative",tag,hj[0],hj[1],curvature)
        assert (hj[0]-M0).contains(0) and hj[1].contains(0) 
        assert curvature<0 if tag=="lower" else curvature>0
        frequency_squared=a0*curvature/e0
        print('static radial curvature, signed proper frequency squared',tag,curvature,frequency_squared)
    lo=B('.69')
    margins=[one]*5
    for i in range(2048):
        r=(lo+(one-lo)*i/2048).union(lo+(one-lo)*(i+1)/2048)
        emin=kinetic(r,False)
        emax=kinetic(r,True)
        enc=emin.union(emax)
        bp=gap/emax-emax/(2*r)
        bm=gap/emin+emin/(2*r)
        dust=(m-m0)/delta-delta/(2*r)
        levels=[speed(r,emax),bp,(1-2*M/r),dust-bm,(1-2*m/r).sqrt()-emax/r]
        assert all(x>0 for x in levels),(r,levels)
        margins=[min(x.lower(),y) for x,y in zip(levels,margins)]
    print('kinetic Q, outer root, exterior lapse, dust root separation, static root margins',margins)
    for flag in (False,True):
        arrival=panel_integral(lambda r:1/speed(r,kinetic(r,flag)).sqrt(),lo,one,1024)
        assert arrival.rad()<B('1e-7')
        print('kinetic arrival at .69 (lower energy, upper energy)',flag,arrival)
    left,right=B('.6986984154'),B('.6986984155')
    assert static(left,stiff(left),m)>M>static(right,stiff(right),m)
    assert speed(left,stiff(left))<0<speed(right,stiff(right))
    print('U1 turning bracket, sided potential signs confirmed',left,right)
    for center in (B('.85'),B('.80')):
        fastest=panel_integral(lambda r:1/speed(r,kinetic(r,False)).sqrt(),center,one,512)
        slowest=panel_integral(lambda r:1/speed(r,kinetic(r,True)).sqrt(),center,one,512)
        reference=panel_integral(lambda r:1/speed(r,stiff(r)).sqrt(),center,one,512)
        assert fastest<slowest<reference
        print('sensor radius, kinetic clock range, U1 clock, strict separation',center,fastest,slowest,reference,reference-slowest)
    print('PASS common-layer kinetic envelopes and prepared clock comparison')
if __name__=='__main__':certify()
