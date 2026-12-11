"""Certify four signed change windows and a common optical phase center with explicit class guards."""
import json,sys,bisect
from pathlib import Path
from flint import arb as F
from causal_tags_inverse import box,rad
from full_phase_inverse import Record
def solve(d,K):
    z=Record(d);unit=d['unit'];ys=[F(s[1])/unit for s in d['bins']]
    errs=[F(row[-1])/unit for row in d['bins']]
    obs=[y+rad(min(er,errs[i-1]) if i else er) for i,(y,er) in enumerate(zip(ys,errs))]
    h=z.t[1]-z.t[0]
    assert all((t-F(j)*h).contains(0) for j,t in enumerate(z.t[:-1]))
    flags=[]
    # Equal-spacing centered second difference is a positive triangular average of F''.
    # Two shifted kernels differ by at most K times the separation in the absence of a signed jump.
    for w in (1,2,3):
        h2=(w*h)**2
        cur=[(obs[i+w]-2*obs[i]+obs[i-w])/h2 if w<=i<len(obs)-w else None for i in range(len(obs))]
        for j in range(3*w,len(obs)-3*w):
            g=cur[j+2*w]-cur[j-2*w]
            if g>4*w*h*K:flags.append((j-3*w,j+3*w,1))
            if g< -4*w*h*K:flags.append((j-3*w,j+3*w,-1))
    flags.sort(key=lambda p:p[1]);chosen=[]
    for mark in flags:
        if not chosen or mark[0]>chosen[-1][1]:chosen.append(mark)
    assert len(chosen)==4,(len(chosen),K,chosen)
    windows=[list(x) for x in chosen]
    for a,b,sign in flags:
        hits=[i for i,(l,r,s) in enumerate(chosen) if a<=r and b>=l and s==sign]
        assert hits
        if len(hits)==1:
            m=windows[hits[0]];m[0]=max(a,m[0]);m[1]=min(b,m[1]);assert m[0]<=m[1]
    centers=[]
    for sign in (1,-1):
        indices=[(a,b) for a,b,s in windows if s==sign];assert len(indices)==2
        (a,b),(c,e)=indices
        lo=(z.area[a]+z.area[c])/2-z.err;hi=(z.area[b]+z.area[e])/2+z.err
        # Invert noisy phase boundaries relative to *known measured crop origin*. lookup
        # provides more than the needed uniform time error, even for fixed absolute phase.
        lt,_=z.lookup(lo/z.area[-1]);ut,_=z.lookup(hi/z.area[-1]);centers.append(lt.union(ut))
    assert centers[0].overlaps(centers[1]);common=centers[0].intersection(centers[1])
    return {'turn':box(common),'event_windows':[[box(z.t[a].union(z.t[b])),s] for a,b,s in windows],
            'necessary_windows':len(flags)}
def run(file,dest):
    raw=json.loads(Path(file).read_text());rows=raw['bins'];a=len(rows)//17;b=len(rows)-len(rows)//41
    origin=rows[a-1][0];d={'unit':raw['unit'],'stamp_error':raw['stamp_error'],
        'bins':[[r[0]-origin,*r[1:]] for r in rows[a:b]]}
    out={'unit':raw['unit'],'origin':origin}
    for clip in ('1','5'):
        z=solve(d,F(clip));out[clip]=z
        print('K, signed mandatory windows, calibrated crop-relative turn',clip,z)
    with (Path(dest)/'result.json').open('x') as ff:json.dump(out,ff)
    print('PASS unmarked unequal crop: under at most two material transitions and stated one-sided smooth background, opposite-leg registration is certified')
def score(file,ans):
    t=json.loads(Path(file).read_text());a=json.loads(Path(ans).read_text())
    S=F(a['origin'])/a['unit'];T=F(t['turn'])-S
    def b(k):return F(k[0]).union(F(k[1]))
    for k in ('1','5'):
        case=a[k];assert b(case['turn']).contains(T)
        for (band,sgn),(j,tick) in zip(case['event_windows'],t['features']):
            assert b(band).contains(F(tick)-S) and sgn==(1 if j==0 else -1)
        print('background bound, certified turn and all four event widths',k,float(2*b(case['turn']).rad()),[float(2*b(o[0]).rad()) for o in case['event_windows']])
    print('PASS registered emissions and unmarked turn checked against independent initial-value integration')
if __name__=='__main__':
    if sys.argv[1]=='score':score(*sys.argv[2:])
    else:run(*sys.argv[2:])
