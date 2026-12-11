"""Independent floating-point illustration of the analytic isolated-contact argument."""
from math import sqrt,exp,log
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import expit
a0,b0=sqrt(.98),sqrt(.8)
e0=a0-b0
h0=e0*(1+(1/(a0*b0)-1)/4)
M=.25
m=.01+a0/b0*.15+(a0/b0-1)*.15**2/2
n1,n2=1/.88**2,1/.84**2
ns,nh=(n1+n2)/2,(1+n1)/2
eta=.00002
def stiffness(n):
    if n==ns:return 0.
    if n==nh:return 1.
    return expit(2*log(abs((n-ns)/(n-nh)))+(n-n1)*(n-n2)/eta)
def rhs(n,y):
    return y[1]/n, y[1]*(1+stiffness(n))/n
turns=[]
for tol in [1e-10,1e-12]:
    sol=solve_ivp(rhs,(1,2.04),(e0,h0),method='DOP853',dense_output=True,rtol=tol,atol=tol*.01,max_step=.0005)
    assert sol.success
    def boost(r):
        rho=sol.sol(1/r**2)[0];E=r*r*rho
        return (M-m)/E-E/(2*r)
    def Q(r):return boost(r)**2-1+2*M/r
    root=brentq(Q,.701,.75,xtol=1e-14)
    assert np.all([Q(r)>0 for r in np.linspace(root+1e-5,1,301)])
    turns.append(root)
    for n,k in [(ns,0),(nh,1)]:
        r=1/sqrt(n);bb=boost(r);D=sqrt(bb**2+2*(M-m)/r)
        rho,enth=sol.sol(n);A=D*(4*enth/rho-3)
        assert stiffness(n)==k and Q(r)>0 and A>0
        def part(d):return A*A*bb/d**2+A*A/d+(1-4*k)*A-(3+12*k)*d
        # The true contact sets 2 R A'=part(D); geometrical derivatives are identical in the trial.
        mb=M-m+(.0002 if k==0 else -.0002)
        d=sqrt(bb**2+2*mb/r)
        trial=k+(part(d)-part(D))/(4*(A+3*d))
        assert trial<0 if k==0 else trial>1
        print('tolerance,R,Q,actual c,wrong-gap c',tol,r,Q(r),k,trial)
assert abs(turns[1]-turns[0])<2e-10
print('PASS smooth constitutive law with isolated causal contacts, first-turn radii',turns)
