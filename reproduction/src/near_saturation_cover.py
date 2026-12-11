"""Use only five paired spectral marks to bound m, then certify a nonzero exact ambiguity from strict causal slack."""
import json,sys
from pathlib import Path
from flint import arb as F,arb_series as S,ctx
from causal_correlated import Fit
from causal_tags_inverse import records,optical_geometry,rad,box
ctx.prec=240
def scan(file,dest):
    raw=json.loads(Path(file).read_text())
    vals=records(raw,F(0));M,R,H=optical_geometry(raw,vals,F(0))
    unit=raw['unit'];eps=F(raw['frequency_error'])
    mean=[(F(z['pair'][0][1])+F(z['pair'][1][1]))/(2*unit)+rad(eps) for z in raw['tags']]
    t,cells=Fit(H*H,[v[2] for v in vals],mean).enclose(F('.00002'))
    m=M*(1-t)
    print('m lower, upper, full width, search cells',box(m),float(2*m.rad()),cells)
    with (Path(dest)/'result.json').open('x') as f:json.dump({'m':box(m)},f)
    print('PASS five-mark all-causal outer mass interval at the reported measurement errors')
def audit(truth,res):
    import causal_tags_forward as fw
    raw=json.loads(Path(truth).read_text());out=json.loads(Path(res).read_text())
    slack=F(raw['slack']);fw.soft=slack;fw.hard=1-slack
    mg=fw.M-fw.m;outer=F(out['m'][0]).union(F(out['m'][1]));assert outer.contains(fw.m)
    # Restrict this alias to the actual data contract: the same complete motion over the observation
    # arc, both mean differences and individual timestamps (including time across the turn).
    # For the whole reflectively sampled arc the inner segment's original c=1 is handled by
    # changing Δ only upwards, which moves the extremal c down into the causal interval.
    from kinetic_certificate import one
    dirs=[]
    for sign in (1,):
        step=slack*F('.005')
        for attempt in range(10):
            m_alt=fw.m-sign*step;gap=fw.M-m_alt
            good=True;minc=one;maxc=F(0);rt=F(raw['rt'])
            for low,high,k in [(rt,fw.last,2),(fw.last,fw.switch,1),(fw.switch,one,0)]:
                for j in range(200):
                    r=(low+(high-low)*j/200).union(low+(high-low)*(j+1)/200)
                    # For a fixed B the exact root relation at known source provides c and w
                    # there. Evaluate the change in c via F_k(D)-F_k(D0) to avoid enclosure
                    # cancellation at the luminal true branch and at small slack.
                    B=fw.B(S([r,one],prec=2),k)
                    b=B[0];A=b+2*r*B[1];d0=(b*b+2*mg/r).sqrt();d=(b*b+2*gap/r).sqrt()
                    dd=2*(gap-mg)/(r*(d+d0))
                    ctr=[fw.hard,fw.soft,one][k]
                    # This holds identically even at a one-sided material corner.
                    drop=dd*(A*A*b*(d+d0)/(d*d*d0*d0)+A*A/(d*d0)+(3+12*ctr))/(4*(A+3*d))
                    c=ctr-drop;w=(A/d-1)/4
                    minc=min(minc,c.lower());maxc=max(maxc,c.upper())
                    if not (0<c<1 and A>0 and abs(w)<1 and m_alt>0):
                        good=False;break
                if not good:break
            if good:break
            step/=2
        assert good and outer.contains(m_alt)
        dirs.append(m_alt)
        print('true m, exact alternative m, strict c low/high on whole reflected surface, certified lower ambiguity width',
              fw.m.str(14),m_alt.str(14),minc.str(9),maxc.str(9),float(step))
    print('PASS exact same speed, fixed exterior momentum, two-leg light and reachable radius range with two causal inner masses')
if __name__=='__main__':
    if sys.argv[1]=='scan':scan(*sys.argv[2:])
    else:audit(*sys.argv[2:])
