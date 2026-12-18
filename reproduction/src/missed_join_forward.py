"""Independent high-precision nonlinear six-coordinate solve and direct event observations."""
import mpmath as mp

mp.mp.dps = 48
a = mp.mpf
nodes, weights = mp.gauss_quadrature(48, 'legendre')
nodes = [(v+1)/2 for v in nodes]
weights = [w/2 for w in weights]
M, H = a('.25'), a('1.37')
u, v = mp.sqrt(a('.98')), mp.sqrt(a('.8'))
impact = a('.15')
m0 = a('.01') + u/v*impact + (u/v-1)*impact**2/2
o, j, i = map(a, ('.98','.89','.85'))
def advance(rho,enth,start,r,slope):
    k=(start/r)**(2+2*slope)
    return rho+enth*(k-1)/(1+slope), enth*k
def quad(fun,lo,hi):
    return (hi-lo)*sum(w*fun(lo+(hi-lo)*v) for w,v in zip(weights,nodes))
def B(m,r,rho):
    energy=rho*r*r
    return (M-m)/energy-energy/(2*r)
def Q(r,boost):
    return boost*boost-1+2*M/r
def rhoref(r):
    den=u-v
    h=den*(1+(1/(u*v)-1)/4)
    # This fixture uses the two material pieces containing measured nodes.
    if r >= a('.88'):
        return advance(den,h,1,r,1)
    return advance(*advance(den,h,1,a('.88'),1),a('.88'),r,0)
marks=[o,j,i]
boosts=[B(m0,r,rhoref(r)[0]) for r in marks]
def required(r,boost,m):
    return (mp.sqrt(boost**2+2*(M-m)/r)-boost)/r
def full(m,vals,details=False):
    z,h,al,be,w,t=vals
    den=required(o,boosts[0],m)
    p0=h
    start=o
    errors=[]
    times=[a(0),a(0),a(0)]
    marks_states={}
    marks_states[o]=(den,h)
    for end,c,cell in [(a('.95'),1,2),(a('.92'),1-al,2),(j,1-be,2),(z,1,1),(i,0,1),(w,0,0)]:
        def ker(r):
            boost=B(m,r,advance(den,h,start,r,c)[0])
            return boost/((1-2*M/r)*mp.sqrt(Q(r,boost)))
        times[cell]+=quad(ker,end,start)
        den,h=advance(den,h,start,end,c)
        if end in (j,i):
            marks_states[end]=(den,h)
            errors.append(den-required(end,boosts[marks.index(end)],m))
        start=end
    def coreB(r): return B(m,r,advance(den,h,w,r,1)[0])
    root_resid=Q(t,coreB(t))
    # The removable difference quotient, evaluated directly at high precision
    # with interior Gauss nodes, avoids imposing Q(t)=0 before solving for t.
    def core(u):
        r=t+(w-t)*u*u
        boost=coreB(r)
        divided=(Q(r,boost)-root_resid)/(r-t)
        return 2*mp.sqrt(w-t)*boost/((1-2*M/r)*mp.sqrt(divided))
    times[0]+=quad(core,0,1)
    if not details:
        return [*errors,times[2],times[1],times[0],root_resid]
    # A single time origin t_Schw(turn)=0 is used for both shells and legs.
    rows=[]
    for k,r in enumerate(reversed(marks)):
        T=sum(times[:k+1]); f=1-2*M/r
        boost=B(m,r,marks_states[r][0]); speed=mp.sqrt(Q(r,boost))
        tort=r+2*M*mp.log(r/(2*M)-1)
        rows.append([r,T,-T-tort,H*(boost-speed),T-tort,H*(boost+speed)])
    launch=advance(marks_states[o][0],p0,o,1,1)
    return rows,launch
def ft(r):
    state=rhoref(i)
    dw,hw=advance(*state,i,a('.84'),0)
    return Q(r,B(m0,r,advance(dw,hw,a('.84'),r,1)[0]))
rt=mp.findroot(ft,(a('.71'),a('.72')))
v0=[a('.88'),rhoref(o)[1],0,0,a('.84'),rt]
base=full(m0,v0)
m=m0-a('.05')
def system(*p):
    return [x-y for x,y in zip(full(m,p),base)]
initial=list(map(a,['.883','.174','.16','.05','.822','.701']))
initial[1]=rhoref(o)[1]+a('.062')
sol=mp.findroot(system,initial,tol=a('1e-38'),maxsteps=15)
ref,p0=full(m0,v0,True)
rival,p1=full(m,sol,True)
print('independent rival z, outer enthalpy, reductions, inner switch, turn')
print(' '.join(mp.nstr(s,27) for s in sol))
for tag,rows,launch in [('reference',ref,p0),('rival',rival,p1)]:
    print(tag,'4pi sigma, 4pi p, p/sigma at common outer R=1',*(mp.nstr(x,22) for x in (launch[0],launch[1]-launch[0],launch[1]/launch[0]-1)))
    print('R, absolute half-duration, U inward, F inward, U outward, F outward (t_turn=0)')
    for row in rows: print(' '.join(mp.nstr(x,24) for x in row))
print('max deviation in 12 readings:',mp.nstr(max(abs(x-y) for s,r in zip(ref,rival) for x,y in zip(s[2:],r[2:])),10))
