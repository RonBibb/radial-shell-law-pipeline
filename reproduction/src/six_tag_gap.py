"""Bound the material between two sampled triplets, including an untagged putative change in stiffness."""
import json,sys
from pathlib import Path
from flint import arb as F,arb_series as S,ctx
from causal_correlated import normalized,Fit
from causal_tags_inverse import records,optical_geometry,box,rad
from math import sqrt
ctx.prec=240;ctx.cap=3
def slope_gates(N,Y):
    a,b=N[4],N[1]
    def sec(i,j,k):
        return (Y[j]-Y[i])/(N[j]**k-N[i]**k)
    sa_lo=2*a*sec(4,3,2);sa_hi=2*a*sec(5,4,2)
    sb_lo=sec(2,1,1);sb_hi=sec(1,0,1)
    return sa_lo,sa_hi,sb_lo,sb_hi
def gap_quantities(h,d,P,V):
    N,Y=normalized(h,d,P,V);a,b=N[4],N[1]
    s0,s1,t0,t1=slope_gates(N,Y)
    def area(s,t):return t*b-a/2*(s+t*t/s)
    return [a,b,Y[4],s0,s1,t0,t1,area(s1,t1)-(Y[1]-Y[4]),a*t0/s1,a*t1/s0]
def precise(h,d,P,V):
    A=gap_quantities(h.mid(),d.mid(),P,V)
    sh=gap_quantities(S([h,F(1)],prec=2),d,P,V)
    sd=gap_quantities(h,S([d,F(1)],prec=2),P,V)
    def slope(z):return z[1] if isinstance(z,S) else F(0)
    return [v+slope(j)*rad(h.rad())+slope(k)*rad(d.rad()) for v,j,k in zip(A,sh,sd)]
def minbox(a,b):return min(a.lower(),b.lower()).union(min(a.upper(),b.upper()))
def positive(a):return max(F(0),a.lower()).union(max(F(0),a.upper()))
def run(file,dest):
    raw=json.loads(Path(file).read_text());assert len(raw['tags'])==6 and 'R' not in raw['tags'][0]
    out={}
    for label,extra,tol in [('nominal','0','5e-9'),('e10','1e-10','1e-7'),('e8','1e-8','2e-6')]:
        data=records(raw,F(extra));M,R,H=optical_geometry(raw,data,F(0));h=H*H
        ep=F(raw['frequency_error'])+F(extra);unit=raw['unit']
        P=[v[2] for v in data]
        V=[(F(z['pair'][0][1])+F(z['pair'][1][1]))/(2*unit)+rad(ep) for z in raw['tags']]
        d,num=Fit(h,P,V).enclose(F(tol))
        a,b,Ya,sa0,sa1,sb0,sb1,G,za,zb=precise(h,d,P,V)
        sa=sa0.lower().union(sa1.upper());sb=sb0.lower().union(sb1.upper())
        zc=za.lower().union(zb.upper())
        assert 0<a<zc<b and sa>0 and sb>0
        scale=d/(2*M*h**F('1.5'))
        cap=positive(G).upper()
        # Clip actual slopes upward using both upper bounds. Monotonicity of the
        # integrated envelope as a function of these endpoints holds also for the
        # bounding pair if the corresponding proposed switch lies inside [a,b].
        test=a*sb1/sa1;assert a<test<b
        deficit=(sb/a*cap).sqrt().upper()
        pcap=(scale*(b*deficit+cap)).upper()
        item={'M':box(M),'m':box(M*(1-d)),'R':[box(z) for z in R],'carrier':box(H),
              'corner':box(2*M*h/zc.sqrt()),'area_scaled':str((scale*cap).upper()),
              'uniform_pressure_offset':str(pcap),'states':[]}
        for radius in map(F,('.875','.88','.89')):
            y=(2*M*h/radius)**2
            assert a<y<b
            U=minbox(sb,sa*y/a)
            integ=sa/(2*a)*((y-a)*(y+a)-positive(y-zc)**2)
            ystar=Ya+integ
            density=scale*(ystar-F(0).union(cap))
            pr=scale*(y*U-ystar+(-y*deficit).lower().union(cap))
            item['states'].append([box(density),box(pr)])
        out[label]=item
        print(label,'m width, upper-envelope transition R range, directed 4pi density area deficit, uniform 4pi pressure offset, pressure bands',
              float(2*(M*(1-d)).rad()),item['corner'],float((scale*cap).upper()),float(pcap),
              [[float(F(pair[1][0])),float(F(pair[1][1]))] for pair in item['states']])
    with (Path(dest)/'inferred.json').open('x') as f:json.dump(out,f)
    print('PASS six uncalibrated paired states and certified stress inside the unsampled transition interval')
def score(truth,inferred):
    y=json.loads(Path(truth).read_text());a=json.loads(Path(inferred).read_text())
    def B(z):return F(z[0]).union(F(z[1]))
    # Evaluate the truth solely from the density and pressure recorded at one stiff
    # tag, one soft tag and the known switch, independently of the inversion formulas.
    nstar=1/F(y['switch'])**2
    low,rho0,p0=map(F,y['tags'][-1]);n0=1/low**2
    up,rho1,p1=map(F,y['tags'][0]);n1=1/up**2
    for name,v in a.items():
        for k in ('M','m','carrier'):assert B(v[k]).contains(F(y[k]))
        assert B(v['corner']).contains(F(y['switch']))
        for tag,rr in zip(v['states'],map(F,('.875','.88','.89'))):
            n=1/rr**2
            if rr.mid()>=F(y['switch']).mid():
                h=(rho0+p0)*(n/n0)**2;r=rho0+(h-rho0-p0)/2;pr=h-r
            else:pr=p1;r=(rho1+p1)*n/n1-p1
            assert B(tag[0]).contains(r) and B(tag[1]).contains(pr),(name,rr,r,pr,tag)
        print(name,'full m width, full inferred upper-envelope transition radius width',float(2*B(v['m']).rad()),float(2*B(v['corner']).rad()))
    print('PASS both masses, envelope transition and stresses at three withheld gap radii enclosed')
if __name__=='__main__':
    if sys.argv[1]=='score':score(*sys.argv[2:])
    else:run(*sys.argv[2:])
