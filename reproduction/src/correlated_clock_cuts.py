"""Two mass cuts retaining derivatives of the complete raw optical calibration.

The search reads only the three pairs of numerical timestamps and frequencies.
It reuses the released chord dynamics and its monotone mass veto. Uncertainty
propagates from the twelve raw coordinates; h, the common span, the measured
time differences, and the optical products are functions of those same inputs.
"""
import argparse,json,sys
from pathlib import Path
from flint import arb as A,arb_series as S,ctx
from causal_tags_inverse import optical_geometry,K,rad
from three_pair_bounds import kernel
from kinetic_certificate import panel_integral

def observe(raw):
    X=[];T=[];P=[];mean=[]
    for i in range(3):
        ti,fi,to,fo=raw[4*i:4*i+4]
        X.append(-(ti+to)/2);T.append((to-ti)/2);P.append(fi*fo);mean.append((fi+fo)/2)
    return X,T,P,mean

def geometry(raw):
    X,T,P,mean=observe(raw)
    M,R,H=optical_geometry(None,[(x,None,p) for x,p in zip(X,P)],0)
    return H**2,M

def calibration(h,raw):
    X,T,P,mean=observe(raw)
    # K_ab / (X_b-X_a) has the common inverse scale of the measured orbit.
    return K(h,P[1],P[2])*(X[1]-X[0])-K(h,P[0],P[1])*(X[2]-X[1])

def parameters(h,raw):
    X,T,P,mean=observe(raw)
    return [h]+P+mean+[X[2]-X[0]], [T[1]-T[0],T[2]-T[1]]

def derivs(s):return s[1] if isinstance(s,S) else A(0)

def load(file,added):
    raw=json.loads(file.read_text());unit=A(raw['unit'])
    assert len(raw['tags'])==3 and all(set(t)=={'pair'} for t in raw['tags'])
    assert all(len(t['pair'])==2 and all(len(x)==2 for x in t['pair']) for t in raw['tags'])
    centers=[A(x)/unit for tag in raw['tags'] for row in tag['pair'] for x in row]
    rawerr=[A(raw['timing_error'])+added,A(raw['frequency_error'])+added]*6
    vals=[x+rad(e) for x,e in zip(centers,rawerr)]
    hc,_=geometry(centers);h,M=geometry(vals)
    pc,tc=parameters(hc,centers);p,t=parameters(h,vals)
    dh=calibration(S([h,1],prec=2),vals)[1]
    assert abs(dh)>0
    gradients=[];timing=[]
    for j in range(12):
        r=vals.copy();r[j]=S([vals[j],1],prec=2)
        hd=-derivs(calibration(h,r))/dh
        pv,tv=parameters(S([h,hd],prec=2),r)
        gradients.append([derivs(x) for x in pv]);timing.append([derivs(x) for x in tv])
    return M,pc,tc,p,gradients,timing,rawerr

def test(calib,mass,side,panels):
    M,pc,tc,p,G,J,err=calib
    mask=(side,side+1);power=side+1
    f0=kernel(mass,pc,mask,power)
    actual=panel_integral(f0,A(0),A(1),max(128,panels//8))
    g=tc[side]-actual
    coords=[]
    for k in range(len(p)):
        if not any(G[j][k] for j in range(12)):coords.append(A(0));continue
        pp=p.copy();pp[k]=S([p[k],1],prec=2);fk=kernel(mass,pp,mask,power)
        val=A(0)
        for j in range(panels):
            cell=(A(j)/panels).union(A(j+1)/panels)
            sample=fk(cell)
            constant=sample[0] if isinstance(sample,S) else sample
            assert constant.is_finite() and constant>0
            val+=derivs(sample)
        coords.append(val/panels)
    for j in range(12):
        derivative=J[j][side]-sum(c*r for c,r in zip(coords,G[j]))
        g+=derivative*rad(err[j])
    return g if side==0 else -g

def search(file,extra,panels,steps):
    cal=load(file,A(extra));M=cal[0]
    ans=[]
    for side in (0,1):
        lo,hi=A(0),M.lower()*63/64
        yes,no=(lo,hi) if side==0 else (hi,lo)
        assert test(cal,yes,side,panels)>0
        for _ in range(steps):
            probe=(yes+no)/2
            if test(cal,probe,side,panels)>0:yes=probe
            else:no=probe
        ans.append(yes)
    return ans

# Rounded outward from an exploratory bisection; the strict replay below
# certifies each tail directly. Acceptance does not rely on the search history.
CASES=[
    ('0','.177221043286','.177221046409'),
    ('1e-10','.1772209348','.1772210942'),
    ('1e-8','.17720392','.17722698'),
]

def main():
    ctx.prec=192;ctx.cap=6
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('file',type=Path)
    cli.add_argument('--search',action='store_true',help='repeat the optional 37-step exploratory search')
    args=cli.parse_args()
    for extra,left,right in CASES:
        cal=load(args.file,A(extra));l,r=A(left),A(right)
        assert 0<l<r<cal[0]
        lo=test(cal,l,0,16384);hi=test(cal,r,1,16384)
        assert lo>0 and hi>0
        print('Added error',extra,'outer interval',left,right,'width',(r-l).str(12),
              'strict witness lower bounds',lo.lower().str(8),hi.lower().str(8),flush=True)
        if args.search:print('Exploratory search',search(args.file,extra,16384,37),flush=True)
    print('PASS both complete tails excluded at every supplied reading-error level.')

if __name__=='__main__':main()
