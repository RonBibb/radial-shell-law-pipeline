"""Joint optical scale and causal shape fit. Keep common nuisance parameters inside each divided difference."""
import math,itertools,json,sys
from pathlib import Path
from flint import arb as F,arb_series as S,ctx
from causal_tags_inverse import records,optical_geometry,rad,box,interior
ctx.prec=240;ctx.cap=3
def normalized(h,d,P,V):
    # S in the paper is named V in this function and means the arithmetic mean frequency.
    z=[h-p for p in P]
    N=[x*x for x in z]
    Y=[n/(v+(v*v+d*x).sqrt()) for n,v,x in zip(N,V,z)]
    return N,Y
def defects(h,d,P,V,triples):
    N,Y=normalized(h,d,P,V);out=[]
    for i,j,k,order,sgn in triples:
        a,b,c=N[i],N[j],N[k]
        # Difference of squares avoids subtracting large correlated node coordinates.
        frac=(P[i]-P[j])/(P[i]-P[k])*(2*h-P[j]-P[i])/(2*h-P[k]-P[i])
        if order==2:frac*= (a+b)/(a+c)
        out.append(sgn*((Y[j]-Y[i])-frac*(Y[k]-Y[i])))
    return out
class Fit:
    def __init__(self,h,P,Smean):
        self.h=h;self.p=P;self.s=Smean
        self.triples=[(i,j,k,ex,sgn) for i,j,k in itertools.combinations(range(len(P)),3) for ex,sgn in ((1,1),(2,-1))]
    def possible(self,lo,hi):
        d=lo.union(hi);h=self.h;P=self.p;V=self.s
        # The P/S errors are independent supersets. Joint variation of h and d is propagated by the mean-value theorem.
        at=defects(h.mid(),d.mid(),P,V,self.triples)
        hd=defects(S([h,F(1)],prec=2),d,P,V,self.triples)
        dd=defects(h,S([d,F(1)],prec=2),P,V,self.triples)
        return all(not a+c[1]*rad(h.rad())+k[1]*rad(d.rad())>0 for a,c,k in zip(at,hd,dd))
    def enclose(self,tol):
        todo=[(F(0),F(1))];oks=[];count=0
        while todo:
            l,r=todo.pop();count+=1
            if not self.possible(l,r):continue
            if r-l<=tol:oks.append((l,r));continue
            m=(l+r)/2;todo.extend(((l,m),(m,r)))
        assert oks
        return min(l for l,r in oks).union(max(r for l,r in oks)),count
def run(file,dest):
    raw=json.loads(Path(file).read_text());out={}
    assert all('R' not in z for z in raw['tags'])
    for label,extra,tol in [('nominal','0','1e-8'),('e10','1e-10','1e-7'),('e8','1e-8','1e-6'),('e7','1e-7','1e-5')]:
        data=records(raw,F(extra));M,R,H=optical_geometry(raw,data,F(0))
        eps=F(raw['frequency_error'])+F(extra);unit=raw['unit']
        p=[x[2] for x in data]
        Smean=[(F(z['pair'][0][1])+F(z['pair'][1][1]))/(2*unit)+rad(eps) for z in raw['tags']]
        t,n=Fit(H*H,p,Smean).enclose(F(tol))
        gap=M*t
        B=[x/H for x in Smean]
        states=[interior(R,B,gap,F(tag)) for tag in ('.85','.905')]
        item={'M':box(M),'m':box(M*(1-t)),'gap':box(gap),'relative_gap':box(t),'R':[box(y) for y in R],
              'carrier':box(H),'interior':[[box(q) for q in row] for row in states]}
        out[label]=item
        print(label,'relative gap, full m width and two pressure widths, cells',t.str(12),float(2*(M*(1-t)).rad()),
              [float(2*row[1].rad()) for row in states],n)
    with (Path(dest)/'inferred.json').open('x') as f:json.dump(out,f)
    print('PASS joint common-scale optical inversion, no mass, radius or launch stress exposed to search')
if __name__=='__main__':run(*sys.argv[1:])
