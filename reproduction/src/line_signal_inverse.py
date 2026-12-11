"""Reconstruct from observed g(U), an areal launch radius and two pre-impact masses only."""
import sys
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp

def inverse(obs,step):
    U=obs['U'][::step];g=obs['g'][::step];b=float(obs['R0'])
    alpha=np.sqrt(1-2*float(obs['pre_inner'])/b);beta=np.sqrt(1-2*float(obs['pre_outer'])/b)
    e=b*(alpha-beta);u=(1/(alpha*beta)-1)/2
    curve=CubicSpline(U,g)
    G=g[0];GU=curve(U[0],1)
    M=(b*u*(1+G**2)/2+(u+.5)*e*G-b*b*GU/G)/(1+u)
    B0=(G**2+1-2*M/b)/(2*G)
    gap=e*(B0+e/(2*b));m=M-gap
    def rhs(t,y):
        return (curve(t)**2-1+2*M/y)/2
    times=obs['U']
    hist=solve_ivp(rhs,(times[0],times[-1]),[b],t_eval=times,rtol=2e-13,atol=3e-15,method='DOP853',max_step=(times[-1]-times[0])/256)
    assert hist.success
    R=hist.y[0];ratio=curve(times);slope=curve(times,1)
    f=1-2*M/R;V=(ratio**2-f)/(2*ratio)
    bp=(ratio**2+f)/(2*ratio)
    bm=np.sqrt(bp*bp+2*gap/R)
    E=2*gap/(bm+bp)
    ep=E/bm*(E/(2*R**2)-(slope/ratio+M/R**2)/ratio)
    P=-ep/(2*R)
    return m,M,R,V,E,P

def run(observations,out):
    folder=Path(observations);dest=Path(out)
    for f in sorted(folder.glob('*_observed.npz')):
        name=f.name.split('_')[0];obs=np.load(f)
        for step in (32,8,2,1):
            m,M,R,V,E,P=inverse(obs,step)
            np.savez(dest/(name+'_'+str(step)+'_reconstruction.npz'),m=m,M=M,R=R,V=V,E=E,P=P)
            print('case, number of sampled frequencies, inferred m,M',name,len(obs['U'][::step]),m,M)
    print('PASS inverse wrote reconstructions without truth arrays')
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
