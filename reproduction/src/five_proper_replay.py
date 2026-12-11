"""Independent outward-rounded initial-value integration from launch. Compare optical differences at all ten crossings."""
from flint import arb as F,arb_series as S,ctx
from pathlib import Path
import json,sys
ctx.prec=256;ctx.cap=12
one=F(1)
def radial(x):return F(0,abs(x).upper())
def run(file,slack='0',dest=None):
    d=json.loads(Path(file).read_text());soft=F(slack);hard=1-soft
    # A fresh reduction of the prepared source in these dimensionless example units.
    b=one;min0=F('.01');out0=F('.1');kick=F('.15')
    l=(1-2*min0).sqrt();k=(1-2*out0).sqrt()
    M=out0+kick;m=min0+l/k*kick+(l/k-1)*kick**2/2
    E=l-k;P0=E*(1/(l*k)-1)/4
    boost=(M-m)/E-E/2
    current=[b,-(boost*boost-1+2*M).sqrt(),E,P0,F(0)]
    def rhs(state,c):
        r,v,D,P,U=state
        beta=(1-2*M/r+v*v).sqrt()
        h=D+P;energy=D*r*r
        # Conservation and the differentiated angular junction give the
        # radial acceleration, including at a simple turn by continuity.
        betaR=2*r*P*((M-m)/energy**2+1/(2*r))+D/2
        drho=-2*h*v/r
        return v,beta*betaR-M/r**2,drho,c*drho,1/(beta+v)
    def coeffs(state,c,N):
        cs=[[x] for x in state]
        for j in range(N):
            fs=rhs([S(v,prec=j+1) for v in cs],c)
            for arr,rate in zip(cs,fs):arr.append(rate[j]/(j+1))
        return cs
    h=F('.0015');t=F(0);count=0
    def reach(state,k,target,orient,c):
        nonlocal t,count
        while count<20000:
            count+=1
            lim=[1,3,2,2,6]
            tube=[x+radial(h*a) for x,a in zip(state,lim)]
            for rate,a in zip(rhs(tube,c),lim):assert abs(rate)<a,(rate,a)
            point=coeffs(state,c,8);bound=coeffs(tube,c,9)
            def at(dt):
                result=[]
                for cs,bs in zip(point,bound):
                    x=bs[9]
                    for z in reversed(cs):x=x*dt+z
                    result.append(x)
                return result
            end=at(h)
            if orient*(end[k]-target)>0:
                assert orient*rhs(tube,c)[k]>0
                lo,hi=F(0),h
                for j in range(85):
                    mid=(lo+hi)/2;v=orient*(at(mid)[k]-target)
                    if v<0:lo=mid
                    elif v>0:hi=mid
                    else:break
                step=lo.union(hi);end=at(step);assert end[k].contains(target)
                end[k]=target;t+=step
                return end
            assert orient*(end[k]-target)<0,(k,target,end[k])
            t+=h;state=end
        raise RuntimeError('Exceeded physical flight span')
    nodes=list(map(F,('.84','.86','.88','.93','.98')))
    # At a material corner the next step uses the new side; all shell states stay continuous.
    order=[(j,-1,(hard if j>=2 else soft)) for j in (4,3,2,1,0)]+[(-1,1,one)]+[(j,1,(one if j==0 else (soft if j<=2 else hard))) for j in (0,1,2,3,4)]
    frames=[];markers=[]
    for j,sign,c in order:
        idx=1 if j==-1 else 0;target=F(0) if j==-1 else nodes[j]
        current=reach(current,idx,target,sign,c)
        r,v,D,P,U=current
        if j==-1:
            turnU=U
            print('direct proper-time turn radius, proper time and receiver time',r.str(16),t.str(16),U.str(16))
            continue
        carrier=F('1.37') if 'R' not in d['tags'][0] else F('1.1')+F('.15')*(11*r).sin()
        signal=carrier*((1-2*M/r+v*v).sqrt()+v)
        uobs,fobs=d['tags'][j]['pair'][int(sign>0)]
        if 'R' in d['tags'][j]:assert F(d['tags'][j]['R']).overlaps(r)
        frames.append((U-F(uobs)/d['unit'],signal-F(fobs)/d['unit']))
        if j in (0,2):markers.append([j,U.str(30)])
    shift=frames[0][0]
    eF=F(d['frequency_error']).upper();eT=F(d['timing_error']).upper()
    maxF=max(abs(df).upper() for dt,df in frames)
    maxT=max(abs(dt-shift).upper() for dt,df in frames)
    print('steps and maximum full-record optical frequency error, timestamp-difference error',count,maxF.str(12),maxT.str(12))
    assert maxF<eF and maxT<2*eT
    if dest:
        (Path(dest)/'truth.json').write_text(json.dumps({'turn':turnU.str(30),'features':markers}))
    print('PASS independent proper-time dynamical integration agrees at all ten tagged emissions within the declared errors')
if __name__=='__main__':run(*sys.argv[1:])
