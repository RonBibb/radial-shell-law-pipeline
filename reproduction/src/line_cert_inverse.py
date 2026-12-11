"""Interval reconstruction from noisy line bins. It reads no hidden trajectory or material law."""
import sys,json
from pathlib import Path
from flint import arb as F
from optical_noise import class_jets,bulk,source,stresses
from kinetic_certificate import one,e0,u,C
from flux_cover import cells,energy
from kinetic_certificate import stiff,a0,b0,m0,M0

def endpoints(x):return [x.lower().str(22),x.upper().str(22)]
def absball(rad):return F(0,rad.upper())
def run(file,out,strides):
    raw=json.loads(Path(file).read_text());folder=Path(out);eps=F(raw['error'])
    assert raw['pre_masses']==['.01','.1'] and raw['launch_radius']=='1'
    assert raw['dust_delta']==['.168','.172'] and raw['dust_eta']==['.95','1.05']
    Mprior,Gprior=bulk();B=F(0);Habs=F(0);Bstart=F(0);Gmax=F(0)
    guards=[one]*3
    d=F('.168').union(F('.172'));eta=F('.95').union(F('1.05'))
    mi=m0+(a0/b0)*d+(a0/b0-1)*d*d*eta/2;mu=d*eta.sqrt()
    for R in cells('.86','1',512):
        g,h,bnd=class_jets(R,Mprior,Gprior)
        B=max(B,bnd);Habs=max(Habs,abs(h).upper());Gmax=max(Gmax,g.upper())
        if R.upper()>F('.98'):Bstart=max(Bstart,bnd)
        el=energy(R,F(0));eu=stiff(R)
        vals=[1-2*Mprior/R,Gprior/eu-eu/(2*R),(mi-m0)/mu-mu/(2*R)-Gprior/el-el/(2*R)]
        assert all(t>0 for t in vals)
        guards=[min(a,b.lower()) for a,b in zip(guards,vals)]
    print('regular observation tube, max |g_UU|, short launch bound, lapse branch dust guards',B.str(8),Bstart.str(8),[v.str(7) for v in guards])
    full=[F(z)/raw['frequency_denominator']+absball(eps) for z in raw['bins']]
    for st in strides:
        stride=int(st);g=full[::stride];n=len(g)-1;dt=F(raw['end'])/n
        assert n*stride==len(full)-1
        # A priori |R_U| <= (g_max^2+1)/2. All chosen launch chords stay in [.98,1].
        count=min(7,n)
        assert dt*count*(Gmax**2+1)/2<F('.02')
        def slope(i,bnd):
            estim=None
            for distance in range(1,count+1):
                for j in (i-distance,i+distance):
                    if j<0 or j>n:continue
                    t=dt*(j-i)
                    q=(g[j]-g[i])/t+absball(bnd*abs(t)/2)
                    estim=q if estim is None else estim.intersection(q)
            return estim
        h0=slope(0,Bstart);M,gap=source(g[0],h0)
        M=M.intersection(Mprior);gap=gap.intersection(Gprior)
        r=one;rows=[];p0=e0*u/2
        for i in range(n+1):
            H=h0 if i==0 else slope(i,B)
            sig,p=stresses(r,g[i],H,M,gap)
            rows.append([endpoints(z) for z in (r,sig,p)])
            if i==n:break
            gi,gj=g[i],g[i+1]
            gcell=gi.union(gj)+absball(B*dt**2/8)
            # Bootstrap the entire cell in the observation tube by strict bounds on R_U.
            rcell=r.union(r-dt/2)
            speed=(gcell*gcell-1+2*M/rcell)/2
            assert speed<0 and speed>F('-.5') and rcell>F('.86') and r.upper()<F('1.000000001')
            # Exact average of the squared linear interpolation with interval endpoints.
            err=B*dt**2/8
            avg=(gi*gi+gi*gj+gj*gj)/3+absball(err*(2*gcell.upper()+err))
            # Taylor-integrate 1/R. R''=g*g_U−M R'/R² throughout this cell.
            v=(gi*gi-1+2*M/r)/2
            acc=gcell*absball(Habs)-M*speed/rcell**2
            corr=2*speed**2/rcell**3-acc/rcell**2
            integral=dt/r-v*dt**2/(2*r**2)+corr*dt**3/6
            r=r+dt*(avg-1)/2+M*integral
        assert sig>e0
        cmean=(p-p0)/(sig-e0)
        print('stride, samples, M, gap, terminal R 4pi_sigma 4pi_p, admissible mean dp/dsigma',stride,n+1,M.str(12),gap.str(12),r.str(12),sig.str(12),p.str(12),endpoints(cmean))
        with (folder/('bands_'+str(stride)+'.json')).open('x') as f:
            json.dump({'stride':stride,'M':endpoints(M),'m':endpoints(M-gap),'rows':rows,'mean':endpoints(cmean)},f)
    print('PASS finite inverse bands from frequency bins and prior class, with no truth inputs')
if __name__=='__main__':run(sys.argv[1],sys.argv[2],sys.argv[3:])
