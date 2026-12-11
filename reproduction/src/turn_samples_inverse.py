"""Recover the local squared sound speed from paired proper-clock line bins at a regular turn."""
import json,sys
from pathlib import Path
from flint import arb as F,arb_series as S
from kinetic_certificate import one,e0,u,stiff
from flux_cover import energy
zero=F(0)
def centered(b):return F(0,abs(b).upper())

def bounds(rt,span,m,M,Kc):
    A=B=K=zero
    p0=e0*u/2
    for i in range(128):
        x=rt+span*i/128;r=x.union(rt+span*(i+1)/128)
        emin=energy(r,zero);emax=stiff(r);R=S([r,one],prec=4)
        E=emin.union(emax);d=(E/r**2);P=p0.union(p0+emax/r**2-e0);H=d+P
        c=zero.union(one);er=-2*r*P
        err=-2*P+4*c*H
        errr=4*H*(centered(Kc)-c*(1+2*c)/r)
        ej=S([E,er,err/2,errr/6],prec=4)
        q=((M-m)/ej-ej/(2*R))**2-1+2*M/R
        A=max(A,(abs(q[1])/2).upper());B=max(B,abs(q[2]).upper());K=max(K,(3*abs(q[3])).upper())
    return A,B,K

def recover(row,m,M,Kc):
    eps=F(row['eps']);h=F(row['h']);scale=row['scale']
    G=[F(k)/scale+centered(eps) for k in row['ticks']]
    rt=2*M/(1-G[0]**2)
    a1=(G[2]-G[1])/2;a2=(G[4]-G[3])/2
    span=F('.06');A,B,K=bounds(rt,span,m,M,Kc)
    assert A*(2*h)**2/2 <span and rt+span<1
    for _ in range(4):
        D=A*B*B/120 + K*A*A/40
        a=(8*a1-a2)/(6*h)+centered((8+32)*D*h**4/6)
        product=(a2-2*a1)/h**3+centered((32+2)*D*h**2)
        assert a>0
        ax=product/a
        span=A*(2*h)**2/2
        A=min(A,(abs(a)+B*span).upper())
        B=min(B,(abs(ax)+K*span).upper())
    R=S([rt,one],prec=3);Q=S([zero,2*a,ax],prec=3)
    E=2*(M-m)/((1-2*m/R+Q).sqrt()+(1-2*M/R+Q).sqrt())
    c=rt*(E[1]-2*rt*E[2])/(2*(rt*E[1]-2*E[0]))
    c=c.intersection(zero.union(one))
    return rt,a,ax,c,(A,B,K)
def run(file,dest):
    d=json.loads(Path(file).read_text())
    assert d['pre']==['.01','.1'] and d['b']=='1'
    allrows=[]
    for row in d['cases']:
        rt,a,ax,c,bds=recover(row,F(d['m']),F(d['M']),F(d['Kc']))
        print('line error, tagged proper spacing, a0, derivative of a, allowed c (endpoints), A B K',row['eps'],row['h'],a.str(11),ax.str(9),
              c.lower().str(11),c.upper().str(11),[x.str(7) for x in bds])
        allrows.append({'eps':row['eps'],'c':[c.lower().str(24),c.upper().str(24)],'a':[a.lower().str(24),a.upper().str(24)]})
    with (Path(dest)/'inferred.json').open('x') as f:json.dump(allrows,f)
    print('PASS five labelled frequencies per noise level; recovered pointwise c with a stated material regularity prior')
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
