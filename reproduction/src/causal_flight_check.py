"""Test the unused half-time-difference information. Bound every causal between-tag completion using only the inverse output and spectrum."""
import sys,json,itertools
from pathlib import Path
from flint import arb as F,ctx
from causal_tags_inverse import records,rad,box
from causal_correlated import normalized
ctx.prec=240
def unpack(x):return F(x[0]).union(F(x[1]))
def run(file,fit,dest):
    raw=json.loads(Path(file).read_text())
    state=json.loads(Path(fit).read_text())['nominal']
    H=unpack(state['carrier']);h=H**2;d=unpack(state['relative_gap']);M=unpack(state['M'])
    p=[x[2] for x in records(raw,F(0))]
    V=[(F(z['pair'][0][1])+F(z['pair'][1][1]))/(2*raw['unit'])+rad(F(raw['frequency_error'])) for z in raw['tags']]
    N,Y=normalized(h,d,p,V);N2=[x*x for x in N]
    slopes=[]
    for i,k in itertools.combinations(range(len(p)),2):
        slopes.append((i,k,(Y[k]-Y[i])/(N[k]-N[i]),(Y[k]-Y[i])/(N2[k]-N2[i])))
    U=[(F(z['pair'][1][0])-F(z['pair'][0][0]))/(2*raw['unit'])+rad(F(raw['timing_error'])) for z in raw['tags']]
    intervals=[];derived=[]
    for j in range(len(p)-1):
        count=2048
        total=F(0);dp=p[j+1]-p[j]
        for k0 in range(count):
            t=(F(k0)/count).union(F(k0+1)/count)
            pp=p[j]+t*dp;x=h-pp;n=x*x
            yl=F(0);yu=max(y.upper() for y in Y)
            for i,k,s1,s2 in slopes:
                vi=Y[i]+(n-N[i])*s1
                wi=Y[i]+(n-N[i])*(n+N[i])*s2
                if i<=j<k:
                    yl=max(yl,wi.lower());yu=min(yu,vi.upper())
                else:
                    yl=max(yl,vi.lower());yu=min(yu,wi.upper())
            assert yl<=yu
            y=yl.union(yu);beta=(n/y-d*y/x)/(2*H);f=pp/h
            Q=beta**2-f
            assert Q>0
            total+=2*M*h*dp/n*beta/(f*Q.sqrt())/count
        actual=U[j+1]-U[j]
        assert total.contains(actual),(j,total,actual)
        intervals.append(total);derived.append(actual)
        print('pair interval, all-causal coordinate-duration envelope and true measured half-difference',
              j,box(total),actual.str(12))
    alt=U[:];alt[2]+=F('.025')
    bad=[i for i,z in enumerate(intervals) if not z.overlaps(alt[i+1]-alt[i])]
    assert len(bad)>=1,bad
    print('preserving every mean and frequency, adding 0.025 to marked half-duration refutes gaps',bad)
    with (Path(dest)/'check.json').open('x') as ff:json.dump({'predicted':[box(x) for x in intervals],
         'received':[box(x) for x in derived],'shift':'.025','rejected':bad},ff)
    print('PASS genuine observations retained and an otherwise identical false registration excluded for all compatible causal completions')
if __name__=='__main__':run(*sys.argv[1:])
