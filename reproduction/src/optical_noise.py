"""Certified uncertainty of a sampled, calibrated spectral ratio for a bounded causal shell class."""
from flint import arb as F,arb_series as S
from kinetic_certificate import a0,b0,e0,u,m0,M0,one,stiff,A,C
from flux_cover import energy,cells
import sys

def hull(a,b):return F(a).union(F(b))

def bulk():
    d=hull('.168','.172');eta=hull('.95','1.05')
    return M0+d,M0-m0-(a0/b0-1)*d*(1+d*eta/2)

def class_jets(R,M,gap,launch=False):
    E=energy(R,F(0)).union(stiff(R));Ep=(2*A*R-2*C/R**3).union((2*A-2*C)*R)
    Epp=Ep/R+2*(2*E-R*Ep)/R**2*hull(0,1)
    x=S([R,one],prec=3);y=S([E,Ep,Epp/2],prec=3)
    bp=gap/y-y/(2*x);f=1-2*M/R
    q=bp[0]**2-f
    assert bp[0]>0 and f>0
    if launch:
        assert q>0
        v=-q.sqrt()
    else:
        # Static and moving states are included, irrespective of orientation of the motion.
        vmax=max(F(0),q.upper()).sqrt()
        v=(-vmax).union(vmax)
    g=(f/(bp[0]-v)) if launch else (f/(bp[0]+v.upper())).lower().union((bp[0]+v.upper()).upper())
    hp=g*bp[1]-M/R**2
    h=g*hp
    dd=hp*bp[1]+g*2*bp[2]*v+2*M*v/R**3
    return g,h,abs(g*hp*hp+g*g*dd).upper()

def source(g,h):
    M=(u*(one+g*g)/2+(u+F('.5'))*e0*g-h/g)/(1+u)
    bp=(g*g+1-2*M)/(2*g)
    gap=e0*(bp+e0/2)
    return M,gap

def stresses(R,g,h,M,gap):
    bp=(g*g+1-2*M/R)/(2*g);bm=(bp*bp+2*gap/R).sqrt();E=2*gap/(bm+bp)
    ep=E/bm*(E/(2*R**2)-(h/(g*g)+M/(g*R**2)))
    return E/(R*R),-ep/(2*R)

def gradient(fn,box):
    grads=[[] for _ in range(2)]
    for col in range(len(box)):
        args=list(box);args[col]=S([box[col],one],prec=2)
        vals=fn(*args)
        for row,z in zip(grads,vals):row.append(abs(z[1]).upper() if isinstance(z,S) else F(0))
    return grads

def run(epslist):
    M,gap=bulk();g0,H0,_=class_jets(one,M,gap,True)
    B,Bnear=F(0),F(0);gr,Hr=None,None
    for R in cells('.62','1',1536):
        g,H,k=class_jets(R,M,gap)
        gr=g if gr is None else gr.union(g)
        Hr=H if Hr is None else Hr.union(H)
        B=max(B,k)
        if R.upper()>F('.98'):Bnear=max(Bnear,k)
    assert gr>0 and B.is_finite()
    source_j=gradient(source,[g0,H0])
    print('global line ratio, slope, curvature bound and early curvature bound',gr.str(8),Hr.str(8),B.str(9),Bnear.str(9))
    print('early ratio and slope bounds, M and gap absolute partials wrt g and g_U',g0.str(8),H0.str(8),[[n.str(7) for n in row] for row in source_j])
    # Product boxes contain the paths of the mean value theorem even when the branches differ.
    bound=[[F(0)]*5 for _ in range(2)]
    for i in range(32):
        R=hull(F('.62')+F('.38')*i/32,F('.62')+F('.38')*(i+1)/32)
        for j in range(40):
            g=hull(gr.lower()+(gr.upper()-gr.lower())*j/40,gr.lower()+(gr.upper()-gr.lower())*(j+1)/40)
            der=gradient(stresses,[R,g,Hr,M,gap])
            for a in range(2):
                for b in range(5):bound[a][b]=max(bound[a][b],der[a][b])
    print('global absolute stress partials wrt R,g,g_U,M,gap; 4pi scale',[[n.str(7) for n in row] for row in bound])
    for txt in epslist:
        eps=F(txt)
        # Choose one fixed mesh optimizing the worst global adjacent-slope bound.
        mesh=2*(eps/B).sqrt()
        # First receiver-time cell stays above .98 using R_U=(g²−f)/2.
        assert (gr.upper()**2+1)*mesh/2<F('.02')
        de=2*eps+B*mesh**2/4
        dH=4*eps/mesh+B*mesh
        dH0=4*eps/mesh+Bnear*mesh
        dM,dgap=[row[0]*2*eps+row[1]*dH0 for row in source_j]
        for known in (True,False):
            dsrc=[F(0),F(0)] if known else [dM,dgap]
            # Both solutions remain in [.62,1], contraction rate at least M_min.
            dr=(gr.upper()*de+dsrc[0]/F('.62'))/M.lower()
            errors=[dr,de,dH,*dsrc]
            ds,dp=[sum(x*y for x,y in zip(row,errors)) for row in bound]
            assert dp.is_finite()
            print('frequency noise, exact source?, retarded spacing, pairwise M R 4pi_sigma 4pi_p discrepancy caps',
                  txt,known,mesh.str(9),dsrc[0].str(8),dr.str(8),ds.str(8),dp.str(8))
    print('PASS uniform finite line-noise bounds, restricted to common guarded times and stated coverage')
if __name__=='__main__':run(sys.argv[1:])
