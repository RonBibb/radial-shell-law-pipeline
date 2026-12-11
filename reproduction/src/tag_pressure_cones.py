"""Verified dual bounds for the exact finite noisy-tag cone; independent attainable inner witnesses."""
import json,sys
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from flint import arb as F
from tag_pressure_chain import data,chain,Impossible,forward,backward,intersect
one=F(1)

def make_rows(qs,ng):
    stride=len(qs)+1
    rows=[]
    for i,q in enumerate(qs):
        j,k=stride+i,stride+i+1
        rows.extend([{j:q,k:-one},{j:-q*q,k:one}])
        for l in range(ng+1):
            s=q+(q*q-q)*F(l)/ng
            t=1/s
            # Quadratic perspectives are above every support tangent.
            rows.append({i:one,i+1:-one,j:-1+q*q*t,k:(1-q*q*t*t)/2})
            rows.append({i:-one,i+1:one,j:(1-s*s/(q*q))/2,k:-1+s/(q*q)})
    rr=[];cc=[];vv=[]
    for k,row in enumerate(rows):
        for col,val in row.items():rr.append(k);cc.append(col);vv.append(float(val))
    return rows,coo_matrix((vv,(rr,cc)),shape=(len(rows),2*stride)).tocsr()

def solve(rows,A,bounds,at,sign):
    n=len(bounds)//2
    c=np.zeros(2*n);c[at]=-sign;c[n+at]=sign
    # The LP chooses multipliers only; signed feasibility is certified below.
    ans=linprog(-c,A_ub=A,b_ub=np.zeros(A.shape[0]),bounds=[(float(a),float(b)) for a,b in bounds],
                method='highs',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
    assert ans.success,ans.message
    res=[F(int(x)) for x in c]
    for mul,row in zip(ans.ineqlin.marginals,rows):
        if mul>=0:continue
        v=F(str(-mul))
        for col,a in row.items():res[col]-=v*a
    # For every truly feasible z, c.z <= (c-A^T lambda).z because Az<=0.
    upper=sum((s*a.union(b)).upper() for s,(a,b) in zip(res,bounds))-sign
    return (upper if sign>0 else -upper),ans.x[:n]

def explicit_path(x,qs,out,at,sign):
    # Move just off the support face. Reconstruct one common vector and verify
    # all four strict edge inequalities, independent of interval endpoint ties.
    lo,hi=out[at]
    lam=F('1e-7') if sign<0 else 1-F('1e-7')
    hs=[None]*len(x);hs[at]=((1-lam)*lo+lam*hi).mid()
    def interior(pair):
        a,b=pair
        if not a.upper()<b.lower():raise Impossible('witness enthalpy has no strict interior')
        return ((a+b)/2).mid()
    for j in range(at-1,0,-1):
        following=(hs[j+1],hs[j+1])
        hs[j]=interior(intersect(out[j],backward(following,x[j+1]-x[j],qs[j])))
    hs[0]=one
    for j in range(at+1,len(x)):
        previous=(hs[j-1],hs[j-1])
        hs[j]=interior(intersect(out[j],forward(previous,x[j]-x[j-1],qs[j-1])))
    for i,q in enumerate(qs):
        h,H=hs[i:i+2];D=x[i+1]-x[i]
        low=H/2-h+q*q*h*h/(2*H); high=H-h/2-H*H/(2*h*q*q)
        if not (q*h<H<q*q*h and low<D<high):raise Impossible('candidate misses a strict cone edge')
    return hs[at]-1-x[at]


def attainable(xs,bb,qs,at,sign):
    # Interior choices carry a signed witness for membership of each frequency bin.
    lo=[a.upper() for a,b in bb]; hi=[b.lower() for a,b in bb]
    lo[0]=hi[0]=F(0)
    assert all(a<=b for a,b in zip(lo,hi))
    centers=[(a+b)/2 for a,b in zip(lo,hi)]
    opt=[max(a,min(F(str(v)),b)) for v,a,b in zip(xs,lo,hi)]
    for t in ('0','.000001','.0001','.001','.01','.1','.3','.6','1'):
        f=F(t)
        # Bring every reported density strictly inside its optical bin.
        f=F('1e-9')+(1-F('1e-9'))*f
        x=[((1-f)*a+f*b).mid() for a,b in zip(opt,centers)]
        assert all(a<xj<b for a,xj,b in zip(lo[1:],x[1:],hi[1:]))
        try:
            out=chain(x,qs)
            val=explicit_path(x,qs,out,at,sign)
        except Impossible:continue
        # All members of this exact x vector are strictly inside each optical bin,
        # apart from the exact anchor and chosen representable bin endpoints.
        return val, t
    return None,None

def run(file,st,ng):
    doc=json.loads(Path(file).read_text());eps=F(doc.get('error','0'))
    x,qs,bb=data(file,st,eps);n=len(x);rq=one
    hs=[(one,one)]
    for q in qs:
        rq=rq*q;hs.append((rq.lower(),(rq*rq).upper()))
    bounds=[(a.lower(),b.upper()) for a,b in bb]+hs
    rows,A=make_rows(qs,ng)
    exact=chain(x,qs) if eps==0 else None
    for i in (n//2,n-1):
        vals=[]
        for sign in (-1,1):
            edge,xs=solve(rows,A,bounds,i,sign)
            if exact:
                witness=exact[i][1 if sign>0 else 0]-1-x[i];mix='exact'
            else:witness,mix=attainable(xs,bb,qs,i,sign)
            assert witness is not None,'primal witness unresolved'
            gap=sign*(edge-witness)
            assert gap>F('-1e-15') and gap<F('.005'),(i,sign,gap)
            vals.append([edge.str(10),witness.str(10),mix])
        print('tag, count, error, rigorous lower/attained, rigorous upper/attained, interpolation mix',i,n,eps.str(4),vals)
    print('PASS directed dual outer bounds and attainable endpoint witnesses for tagged pressure')
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
