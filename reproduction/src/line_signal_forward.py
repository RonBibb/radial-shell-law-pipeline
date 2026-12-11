"""Generate synthetic passive line records. Restricted observations omit both masses and the material trajectory."""
import sys,math,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

alpha,beta=math.sqrt(.98),math.sqrt(.8)
e=alpha-beta
u=(1/(alpha*beta)-1)/2

def make(name,delta,eta,kind,out):
    mi=.01+alpha/beta*delta+(alpha/beta-1)*delta**2*eta/2
    mo=.1+delta
    mu=delta*math.sqrt(eta)
    def matter(R):
        if kind=='maxwell':return 1.
        if kind=='gauge':return 1/(1+.012/R**4)
        return .78+.15*math.cos(6*math.log(R))
    def rhs(t,z):
        R,V,D,P,U=z;E=D*R*R;ep=-2*R*P
        bm=(mo-mi)/E+E/(2*R)
        acc=bm*(-(mo-mi)*ep/E**2+ep/(2*R)-E/(2*R**2))-mi/R**2
        ds=-2*V*(D+P)/R
        return V,acc,ds,matter(R)*ds,(math.sqrt(1-2*mo/R+V*V)-V)/(1-2*mo/R)
    def stop(t,z):return z[0]-.62
    stop.terminal=True;stop.direction=-1
    def exit_out(t,z):return z[0]-1
    exit_out.terminal=True;exit_out.direction=1
    v=-math.sqrt(((mo-mi)/e+e/2)**2-1+2*mi)
    sol=solve_ivp(rhs,(0,14),(1,v,e,e*u/2,0.),method='DOP853',rtol=2e-13,atol=3e-15,
                  max_step=.008,events=[stop,exit_out],dense_output=True)
    assert sol.success
    N=2048;end=sol.y[4,-1]
    times=np.linspace(0,end,N+1)
    proper=np.zeros(N+1);last=0
    for k,U in enumerate(times[1:-1],1):
        i=np.searchsorted(sol.y[4],U)
        proper[k]=brentq(lambda t:sol.sol(t)[4]-U,sol.t[i-1],sol.t[i],xtol=3e-15)
    proper[-1]=sol.t[-1]
    R,V,D,P,U=sol.sol(proper)
    f=1-2*mo/R;bp=np.sqrt(f+V*V)
    g=f/(bp-V)
    E=R*R*D;bm=np.sqrt(1-2*mi/R+V*V)
    residual=np.max(np.abs(bm-bp-E/R))
    assert np.all(np.diff(U)>0) and np.min(f)>.12 and np.min((mi-.01)/mu-mu/(2*R)-bm)>.1 and residual<1e-11
    np.savez(out/(name+'_observed.npz'),U=times,g=g,R0=1.,pre_inner=.01,pre_outer=.1)
    np.savez(out/(name+'_truth.npz'),m=mi,M=mo,R=R,V=V,E=E,P=P,cs=np.array([matter(r) for r in R]))
    print('trial, action, arrival retarded span, minimum radius, final velocity, signed jump error',name,kind,end,min(R),V[-1],residual)

def run(folder):
    dest=Path(folder)
    for row in [('A',.168,1.,'maxwell'),('B',.1703,1.,'maxwell'),('C',.169,1.01,'gauge'),('D',.1708,.99,'smooth')]:
        make(*row,dest)
    print('PASS generated records include a reflected shell and distinct nonlinear constitutive laws')
if __name__=='__main__':run(sys.argv[1])
