"""High-precision unreduced signed-junction replay, independent of the polynomial desingularization."""
import mpmath as mp
from critical_survival import Survival
from early_arrival import Earliest
from flint import arb as F
def prepare():
    f=mp.mpf
    a,b=mp.sqrt(f('.98')),mp.sqrt(f('.8'));e=a-b;u=(1/(a*b)-1)/2
    A=e*(2-u)/4;B=e*(2+u)/4
    def static(R,d):
        m=f('.01')+a/b*d+(a/b-1)*d*d/2
        E=A*R*R+B/R**2
        return m+E*mp.sqrt(1-2*m/R)-E*E/(2*R)-f('.1')-d
    r,delta=mp.findroot(lambda x,d:(static(x,d),mp.diff(lambda zz:static(zz,d),x)),(f('.65'),f('.17')))
    m=f('.01')+a/b*delta+(a/b-1)*delta**2/2;M=f('.1')+delta
    return A,B,m,M,r
def direct(J,upper,ng):
    A,B,m,M,r=prepare()
    a=mp.mpf('.62');b=mp.mpf(1);q=mp.exp(-J)
    if upper:
        cut=r/mp.sqrt(q)
        energies=[lambda R:(A+B*q*(1-q)/r**4)*R*R+B*q/R**2,
                  lambda R:(A-B/cut**4)*R*R+2*B/cut**2,
                  lambda R:A*R*R+B/R**2]
        nodes=[a,r,cut,b];width=cut-r
    else:
        cut=mp.sqrt(q)
        AA=A+B*(1/q-1);BB=B*q
        energies=[lambda R:(AA-BB/r**4)*R*R+2*BB/r**2,
                  lambda R:AA*R*R+BB/R**2,
                  lambda R:(A-B)*R*R+2*B]
        nodes=[a,r,cut,b];width=mp.sqrt(J)
    z,w=mp.gauss_quadrature(ng,'legendre')
    tot=0
    for lo,hi,E in zip(nodes,nodes[1:],energies):
        grid={lo,hi}
        gap=width/4
        while gap<1:
            if lo<r-gap<hi:grid.add(r-gap)
            if lo<r+gap<hi:grid.add(r+gap)
            gap*=2
        points=sorted(grid)
        def inv(R):
            e=E(R)
            Q=((M-m)/e+e/(2*R))**2-1+2*m/R
            assert Q>0 and (M-m)/e>e/(2*R)
            return 1/mp.sqrt(Q)
        for u,v in zip(points,points[1:]):
            tot+=(v-u)/2*mp.fsum(ww*inv((u+v)/2+(v-u)*zz/2) for ww,zz in zip(w,z))
    return tot
def main(fn):
    mp.mp.dps=72
    latest=Survival(fn);early=Earliest(fn)
    for st in ('.1','.01','1e-4','1e-8'):
        for flag,directed in ((False,early),(True,latest)):
            j=mp.mpf(st);lo,hi=[direct(j,flag,n) for n in (16,28)]
            ref=directed.flight(F(st),128)
            assert ref.contains(F(mp.nstr(hi,60)))
            assert abs(hi-lo)<mp.mpf('2e-13')
            print('J, latest, straight signed-junction flight, order change, inside directed enclosure',st,flag,mp.nstr(hi,17),mp.nstr(hi-lo,5),ref.str(9))
    print('PASS independent critical source and unrestricted radial coordinates, both extremal clocks')
if __name__=='__main__':
    import sys
    main(sys.argv[1])
