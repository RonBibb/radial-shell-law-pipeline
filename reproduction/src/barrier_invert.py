"""Infer material at an exposed threshold using only a finite critical-boundary table."""
import sys,json
from flint import arb as F,ctx
ctx.prec=240
def infer(S,X,Y,C=None):
    r=X/Y+S+Y/4
    E=(r*Y).sqrt()
    D=r-S-Y/2
    assert D>0
    sig=E/(4*F.pi()*r*r)
    v=(r/D-1)/4
    vals={'exposed R':r,'E':E,'surface density':sig,'p/sigma':v}
    if C is not None:
        assert C>0
        Rs=D*C/Y
        Ds=Rs-1+C/2
        log_sig=-C*(r+3*D)/(2*r*Y)
        vs=(D*Rs-r*Ds)/(4*D*D)
        cs=v+vs/log_sig
        lam=(Y/(2*r*D**2*C)).sqrt()
        vals.update({'c_s^2':cs,'lambda':lam,'one-sided dwell coeff':1/(2*lam)})
    return vals
def read(fn):
    with open(fn) as f:raw=json.load(f)
    q=raw['x_denominator'];base=F(raw['s_base'])
    vals={row['offset']: (F(row['x_lower_numerator'])/q).union(F(row['x_upper_numerator'])/q) for row in raw['rows']}
    return base,vals
def show(title,vals):
    print(title)
    for name,num in vals.items():print(' ',name,'[',num.lower().str(13),',',num.upper().str(13),']')
def run(fn,err):
    base,x=read(fn)
    for k in x:x[k]=x[k]+F(0,F(err).upper())
    for hh,HH in (('.0001','.0005'),('.00001','.0001')):
        h,H=F(hh),F(HH)
        L,U=(x['0']-x['-'+hh])/h,(x[hh]-x['0'])/h
        Y=-L.union(U)
        show('at commanded center, known by convexity, binary error '+err+' and h '+hh,infer(base,x['0'],Y))
        C=(x[hh]-2*x['0']+x['-'+hh])/h**2
        if C<=0 or C.contains(0):
            print('second differences do not certify strict positive curvature at this resolution',C)
            continue
        left=(x['-'+hh]-x['-'+HH])/(H-h)
        right=(x[HH]-x[hh])/(H-h)
        Y=-left.union(right)
        s=(base-h).union(base+h)
        X=x[hh].union(x['-'+hh])
        show('at one common threshold in [s-h,s+h], finite five-reading witness',infer(s,X,Y,C))
    print('PASS no constitutive function or radius used as an inverse input')
if __name__=='__main__':run(sys.argv[1],sys.argv[2] if len(sys.argv)>2 else '0')
