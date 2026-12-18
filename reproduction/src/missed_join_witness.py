"""Verify a one-sided family fitting the same three ideal pairs away from a material join.

Run with Python 3 and python-flint. Units G=c=b=1. Directed ball arithmetic
verifies the Jacobian signs in an implicit-function argument, not a finite
mass displacement. The known reference generates the common exact six
frequencies and six times. Both shells are allowed their own causal material.
"""
from flint import arb, arb_mat, arb_series, ctx

ctx.prec = 180
# Each outer Taylor integration panel uses exact even midpoint coefficients
# through degree 4 and a range enclosure of the degree-6 remainder.
ctx.cap = 9

class Dual:
    """One parameter derivative. Values may themselves be Taylor jets in radius."""
    def __init__(self, v, d=0):
        self.v, self.d = v, d

    def __add__(self, y):
        y = dual(y)
        return Dual(self.v+y.v, self.d+y.d)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.v, -self.d)

    def __sub__(self, y):
        return self+(-dual(y))

    def __rsub__(self, y):
        return dual(y)+(-self)

    def __mul__(self, y):
        y = dual(y)
        return Dual(self.v*y.v, self.d*y.v+self.v*y.d)

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = dual(y)
        ratio = self.v/y.v
        return Dual(ratio, (self.d-ratio*y.d)/y.v)

    def __rtruediv__(self, y):
        return dual(y)/self

    def sqrt(self):
        value = self.v.sqrt()
        return Dual(value,self.d/(2*value))

    def log(self):
        return Dual(self.v.log(),self.d/self.v)

    def exp(self):
        value = self.v.exp()
        return Dual(value,value*self.d)

def dual(x):
    return x if isinstance(x,Dual) else Dual(x)

def square(x):
    return x*x

def fourth(x):
    return square(square(x))

def divroot(x):
    return x.sqrt()

M = arb('0.25')
impact = arb('0.15')
pre_in,pre_out = arb('.98').sqrt(),arb('.8').sqrt()
mass = arb('.01')+pre_in/pre_out*impact+(pre_in/pre_out-1)*impact**2/2
rho0 = pre_in-pre_out
h0 = rho0*(1+(1/(pre_in*pre_out)-1)/4)
outer,mid,inner = map(arb,('.98','.89','.85'))
z0,w0 = arb('.88'),arb('.84')

def advance(a,r,c,rho,h):
    """Surface density 4πσ and enthalpy 4π(σ+p), for constant dp/dσ=c."""
    s = (dual(a)/r).log()*(2+2*c)
    ratio = s.exp()
    return rho+h*(ratio-1)/(1+c),h*ratio

def original_state(r):
    if r >= z0:
        rho,h = advance(arb(1),r,arb(1),rho0,h0)
    else:
        rho,h = advance(arb(1),z0,arb(1),rho0,h0)
        rho,h = advance(z0,r,arb(0),rho,h)
    E = rho*square(r)
    B = (M-mass)/E-E/(2*r)
    return B.v, rho.v, h.v

def endpoint_density(r,B,m):
    gap = M-m
    return 2*gap/(square(r)*(divroot(square(B)+2*gap/r)+B))

def coeff(f,j):
    if isinstance(f,arb_series):
        return f[j]
    return f if j==0 else arb(0)

def integrate_derivative(fn,panels):
    total=arb(0)
    step=arb(1)/panels
    for i in range(panels):
        center=(i+arb('.5'))*step
        c=fn(arb_series([center,1],prec=7)).d
        box=fn(arb_series([center+arb(0,(step/2).upper()),1],prec=7)).d
        val=sum(coeff(c,j)*(step/2)**j/(j+1) for j in (0,2,4))
        error=abs(coeff(box,6))*(step/2)**6/7
        assert val.is_finite() and error.is_finite()
        total += step*(val+arb(0,error.upper()))
    return total

def columns(column,panels):
    """Four equations: density at two marks, plus the two interval times."""
    dz,dh,da,db,dm = (int(i==column) for i in range(5))
    z=Dual(z0,dz); m=Dual(mass,-dm)
    h=Dual(original_state(outer)[2],dh)
    rho=endpoint_density(outer,original_state(outer)[0],m)
    total=[arb(0),arb(0)]
    errs=[]
    # The only nonsaturated candidate slopes can occur on two neighboring
    # portions of the outer observed interval.
    segments=[
      (outer,arb('.95'),Dual(arb(1)),1),
      (arb('.95'),arb('.92'),Dual(arb(1),-da),1),
      (arb('.92'),mid,Dual(arb(1),-db),1),
      (mid,z,Dual(arb(1)),0),
      (z,inner,Dual(arb(0)),0)]
    for idx,(a,b,c,cell) in enumerate(segments):
        def integrand(t):
            r=dual(b)+(dual(a)-b)*t
            density,_=advance(a,r,c,rho,h)
            E=square(r)*density
            B=(M-m)/E-E/(2*r)
            f=1-2*M/r
            return (dual(a)-b)*B/(f*divroot(square(B)-f))
        total[cell] += integrate_derivative(integrand,panels)
        rho,h=advance(a,b,c,rho,h)
        if idx in (2,4):
            r=(mid,inner)[idx==4]
            errs.append((rho-endpoint_density(r,original_state(r)[0],m)).d)
    return errs+total

def core_check(panels):
    """Vary the unobserved inner material switch to keep time to first mark."""
    _,rho,h=original_state(inner)
    w=Dual(w0,1)
    rw,hw=advance(inner,w,arb(0),rho,h)
    aa=rw-hw/2
    bb=hw*fourth(w)/2
    gap=M-mass
    def energy(r):
        return aa*square(r)+bb/square(r)
    def B(r):
        e=energy(r)
        return gap/e-e/(2*r)
    def Q(r):
        return square(B(r))-(1-2*M/r)
    lo,hi=arb('.712'),arb('.715')
    assert Q(lo).v<0 and Q(hi).v>0
    t=lo.union(hi)
    for _ in range(10):
        deriv=Q(arb_series([t,1],prec=2)).v[1]
        assert deriv>0
        t=t.intersection(t.mid()-Q(t.mid()).v/deriv)
    deriv=Q(arb_series([t,1],prec=2)).v[1]
    tr=Dual(t,-Q(t).d/deriv)
    def integrand(u):
        r=tr+(w-tr)*square(u)
        er,et=energy(r),energy(tr)
        e_div=(r+tr)*(aa-bb/(square(r)*square(tr)))
        b_div=-gap*e_div/(er*et)-(tr*e_div-et)/(2*r*tr)
        q_div=(B(r)+B(tr))*b_div-2*M/(r*tr)
        return 2*divroot(w-tr)*B(r)/((1-2*M/r)*divroot(q_div))
    inside=integrate_derivative(integrand,panels)
    # For fixed shell state at the first mark, varying w changes the lower
    # limit of the soft interval and leaves that interval's kernel fixed.
    f=1-2*M/w0
    soft_B=B(w).v
    derivative=inside-soft_B/(f*(square(soft_B)-f).sqrt())
    print('Simple turn, dQ/dR and d(time to inner mark)/dw:',
          t.str(15),deriv.str(11),derivative.str(12),flush=True)
    assert not derivative.contains(0)

def main():
    cols=[columns(i,24) for i in range(5)]
    mat=arb_mat([[cols[j][i] for j in range(4)] for i in range(4)])
    rhs=arb_mat([[-s] for s in cols[4]])
    det=mat.det()
    assert not det.contains(0)
    values=mat.solve(rhs)
    print('determinant enclosed:',det.str(12))
    print('dz, dh, da, db per interior mass decrease:',
          *(values[i,0].str(14) for i in range(4)),flush=True)
    assert values[2,0]>0 and values[3,0]>0
    core_check(80)
    print('PASS nonsingular timing match and strictly admissible one-sided material changes')

if __name__=='__main__':main()
