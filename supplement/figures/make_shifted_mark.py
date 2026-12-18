"""Plot the generating and smallest-mass shells for the displaced observations.

Run with the extracted reproduction directory. The ballistic and material
profiles are approximations to the exact endpoint verified by its interval
certificate. Times are integrated separately across the material pieces.
"""
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

archive=Path(sys.argv[1])
receipt=(archive/'expected/check_shifted_lower_endpoint.log').read_text().splitlines()[0]
lo,hi=map(float,re.findall(r'\[(0\.023\d+)',receipt)[:2])
minimum=(lo+hi)/2
M=0.25
outer,middle,inner=0.98,0.89,0.85
v,u=np.sqrt(.8),np.sqrt(.98)
reference_mass=.01+u/v*.15+(u/v-1)*.15**2/2
density0=u-v
h0=density0*(1+(1/(u*v)-1)/4)

def advance(density,h,start,r,k):
    factor=(start/r)**(2+2*k)
    return density+h*(factor-1)/(1+k),h*factor

def generating(r):
    dense,enthalpy=advance(density0,h0,1.,.88,1.)
    return np.where(r>=.88,advance(density0,h0,1.,r,1.)[0],advance(dense,enthalpy,.88,r,0.)[0])

def B(r,density,m):
    energy=density*r**2
    return (M-m)/energy-energy/(2*r)

radii=np.array([outer,middle,inner])
boosts=B(radii,generating(radii),reference_mass)
a,b,c=1/radii**2
gap=M-minimum
ra,rb,rc=2*gap/(radii**2*(np.sqrt(boosts**2+2*gap/radii)+boosts))
y=(rc-rb)/(c-b)
d=rb-ra
t1=(b-d/y)+np.sqrt((b-d/y)**2-a*a)
t2=a+np.sqrt(a*a-b*b+2*b*d/y)
s1,s2=1/np.sqrt(t1),1/np.sqrt(t2)

def profiles(r,theta):
    n=1/r**2
    d1=np.where(n<t1,ra+y*(n*n-a*a)/(2*t1),rb+y*(n-b))
    d2=np.where(n<t2,ra+y*t2*(n-a)/b,rb+y*(n*n-b*b)/(2*b))
    rho=np.where(r<middle,rb+y*(n-b),(1-theta)*d1+theta*d2)
    slope1=np.where(n<t1,y*n/t1,y)
    slope2=np.where(n<t2,y*t2/b,y*n/b)
    derivative=(1-theta)*np.where(n<t1,y/t1,0)+theta*np.where(n<t2,0,y/b)
    stiffness=np.where(r<middle,0,n*derivative/((1-theta)*slope1+theta*slope2))
    return rho,stiffness

def clock(r,density,m):
    boost=B(r,density,m)
    f=1-2*M/r
    return boost/(f*np.sqrt(boost**2-f))

observed=quad(lambda r:clock(r,generating(r),reference_mass),middle,outer)[0]
def mismatch(theta):
    value=quad(lambda r:clock(r,profiles(r,theta)[0],minimum),middle,outer,points=[s1,s2])[0]
    return value-observed
theta=brentq(mismatch,.80,.81)
grid=np.unique(np.r_[np.linspace(inner,outer,1100),inner,.86,.88,middle,s1,s2,outer])
material,boost_differences=profiles(grid,theta)[1],1e4*(B(grid,profiles(grid,theta)[0],minimum)-B(grid,generating(grid),reference_mass))
marks=[inner,middle,outer]
assert np.max(np.abs(boost_differences[np.searchsorted(grid,marks)]))<1.e-6
assert abs(boost_differences[np.searchsorted(grid,.86)])>0.1

navy,orange,teal="#174560","#b24b15","#047b71"
fig,axes=plt.subplots(1,2,figsize=(7.05,2.7),layout="constrained")
axes[0].step(grid,np.where(grid<=.88,0.,1.),where="pre",color=navy,lw=2.,label="Generating")
# Splitting the material plot prevents slanted segments across a true jump.
for j,(left,right) in enumerate(zip([inner,middle,s1,s2],[middle,s1,s2,outer])):
    r=np.linspace(left+1e-10,right-1e-10,140)
    axes[0].plot(r,profiles(r,theta)[1],color=orange,ls="--",lw=1.9,
                 label="Minimum mass" if j==0 else None)
for switch in [middle,s1,s2]:
    side=profiles(np.array([switch-1e-10,switch+1e-10]),theta)[1]
    axes[0].plot([switch,switch],side,color=orange,ls="--",lw=1.15)
axes[0].set(ylabel=r"Surface slope $\mathrm{d}p/\mathrm{d}\sigma$",title="(a) Material between samples",
            ylim=(-.06,1.08),yticks=[0,.5,1])
axes[0].legend(loc="center",bbox_to_anchor=(.55,.50),fontsize=7.3,frameon=False)
axes[1].axhline(0,color=".55",lw=.7)
axes[1].plot(grid,boost_differences,color=teal,lw=1.8)
axes[1].scatter(marks,np.zeros(3),color=navy,s=20,zorder=3)
axes[1].scatter([.86],boost_differences[np.searchsorted(grid,[.86])],marker="D",
                facecolors="white",edgecolors=orange,s=28,zorder=3)
axes[1].set(ylabel=r"$10^4(B_\mathrm{min}-B_\mathrm{gen})$",title="(b) Motion between samples")
for ax in axes:
    for r in marks:ax.axvline(r,color=".76",lw=.7,ls=":",zorder=0)
    ax.set(xlabel=r"Shell radius $R/b$",xlim=(.846,.984),xticks=[.85,.89,.92,.95,.98])
    ax.tick_params(labelsize=8)
    ax.spines[["right","top"]].set_visible(False)
    ax.title.set_fontsize(10)
fig.savefig(Path(__file__).resolve().with_name("shifted-mark.pdf"),metadata={"CreationDate":None,"ModDate":None})
