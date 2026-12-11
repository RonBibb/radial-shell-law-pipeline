"""Rounded constitutive switch, fixed masses and true rays. Compare entire six-tag records and pressure at the omitted kink."""
from flint import arb as F,arb_series as S,ctx
import sys
from causal_tags_forward import M,m,one,state as base,switch,last,panel_integral
ctx.prec=240
gap=M-m
def make(w):
    nstar=1/switch**2;Ds,hs=base(switch,0)
    A=1-w;B=1+w
    # q_y is continuously differentiable for w>0 and q'(n) is an average
    # of shifted admissible slopes. It exactly agrees with the old slope off the window.
    if w==0:loss=F(0)
    else:loss=hs*((B/A).log()/(2*w)-1)/2
    left=switch*A.sqrt();right=switch*B.sqrt()
    def matter(r,k):
        if k in (0,1,2):
            D,h=base(r,k)
            if k: D-=loss
            return D,h
        y=(switch/r)**2;y0=1/B
        D0=Ds+hs*(y0*y0-1)/2
        avg=(B-1/(2*y)-A*A*y/2)/(2*w)
        D=D0+hs*(B*(y-y0)-(y/y0).log()/2-A*A*(y*y-y0*y0)/4)/(2*w)
        return D,hs*y*avg
    def beta(r,k):
        D,_=matter(r,k);E=D*r*r
        return gap/E-E/(2*r)
    def Q(r,k):return beta(r,k)**2-1+2*M/r
    lo,hi=F('.70'),F('.73');assert Q(lo,2)<0<Q(hi,2)
    for _ in range(170):
        r=(lo+hi)/2
        if Q(r,2)<0:lo=r
        elif Q(r,2)>0:hi=r
        else:break
    rt=lo.union(hi)
    D,h= matter(last,2);aa=D-h/2;bb=h*last**4/2
    E0=aa*rt**2+bb/rt**2
    def inn(z):
        r=rt+z*z
        E=aa*r*r+bb/r**2;slope=(r+rt)*(aa-bb/(r*r*rt*rt))
        bd=-gap*slope/(E*E0)-(rt*slope-E0)/(2*r*rt)
        qr=(beta(r,2)+beta(rt,2))*bd-2*M/(rt*r)
        return 2*beta(r,2)/((1-2*M/r)*qr.sqrt())
    T=panel_integral(inn,F(0),(last-rt).sqrt(),1024)
    rr=last;arr=[]
    for r in map(F,('.842','.856','.872','.895','.932','.976')):
        mid=[z for z in (left,right) if rr<z<r]
        if w==0 and len(mid)==2:mid=mid[:1]
        for top in mid+[r]:
            center=(rr+top)/2
            k=1 if center<left else (0 if center>right else 3)
            def clock(s):return beta(s,k)/((1-2*M/s)*Q(s,k).sqrt())
            T+=panel_integral(clock,rr,top,128)
            rr=top
        k=1 if r<left else 0
        v=Q(r,k).sqrt();b=beta(r,k)
        arr.append((T,F('1.37')*(b-v),F('1.37')*(b+v)))
    D,h=matter(switch,3 if w>0 else 0)
    return h-D,arr,loss
def run(widths):
    p0,ref,_=make(F(0));logs=[]
    for txt in widths:
        w=F(txt);p,arr,loss=make(w)
        deltaP=abs(p-p0)
        times=max(abs(a[0]-b[0]).upper() for a,b in zip(arr,ref))
        freq=max(abs(a[i]-b[i]).upper() for a,b in zip(arr,ref) for i in (1,2))
        core=max(abs(a[0]-b[0]).lower() for a,b in zip(arr,ref))
        assert core>0
        logs.append((deltaP/w,times/w**2,freq/w**2))
        print('width, scaled pressure discrepancy at unsampled transition, 4pi density loss, greatest time and spectral changes',txt,
              deltaP.str(12),loss.str(12),times.str(10),freq.str(10))
    for j in range(3):
        vals=[s[j] for s in logs]
        assert min(v.lower() for v in vals)>0 and max(v.upper() for v in vals)/min(v.lower() for v in vals)<F('1.15')
    print('PASS continuum of rounded central switches. Six-tag spectral and time errors scale quadratically while hidden pressure error is linear.')
if __name__=='__main__':run(sys.argv[1:])
