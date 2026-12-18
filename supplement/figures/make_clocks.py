"""Draw the extremal laws and coordinate flight times for the regular-cell benchmark."""
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid
from flint import arb, ctx

archive = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(archive / "src"))
import causal_tags_forward as model

ctx.prec = 192
model.soft = arb(".001")
model.hard = 1 - model.soft
M, m = float(model.M), float(model.m)
a, b = 1/.98**2, 1/.72**2
def reference(n):
    r = 1/np.sqrt(n)
    piece = 0 if r >= .88 else 1 if r >= .84 else 2
    rho, enthalpy = model.state(arb(r),piece)
    return float(rho), float(enthalpy)/n
rho_a, u = reference(a)
rho_b, v = reference(b)
inc = rho_b-rho_a
late = 2*u*(b*v-a*u-inc)/(v*v-u*u)
k = np.sqrt((2*inc-b*v+a*u)/(b/v-a/u))
n = np.unique(np.r_[np.linspace(a,b,1001),late,late*v/u,a*k/u,b*k/v,1/.84**2,1/.88**2])
ref = np.array([reference(x) for x in n])
first = np.minimum(v,np.maximum(u,u*n/late))
last = np.maximum(v*n/b,np.minimum(k,u*n/a))

fig,axes=plt.subplots(1,2,figsize=(7.05,2.78),layout="constrained")
navy,teal,orange="#174560","#047b71","#b24b15"
for name,density,slopes,color,style in [
    ("Earliest",rho_a+cumulative_trapezoid(first,n,initial=0),first,teal,"-"),
    ("Latest",rho_a+cumulative_trapezoid(last,n,initial=0),last,orange,"--"),
    ("Reference",ref[:,0],ref[:,1],navy,":")]:
    energy=density/n
    root=np.sqrt(n)
    B=(M-m)/energy-energy*root/2
    f=1-2*M*root
    clock=cumulative_trapezoid(B/(2*n*root*f*np.sqrt(B*B-f)),n,initial=0)
    targets={"Earliest":2.9299477809,"Latest":3.3107297504,"Reference":3.3104418735}
    # Float evaluations draw these curves. Separate interval quadrature gives the printed endpoints.
    assert abs(clock[-1]-targets[name])<.0001
    axes[0].plot(n,slopes,color=color,ls=style,label=name,lw=2.0)
    axes[1].plot(n,clock,color=color,ls=style,label=name,lw=2.0)
axes[0].set(ylabel=r"$\mathrm{d}(4\pi b\sigma)/\mathrm{d}(nb^2)$",title="(a) Slopes joining the same states")
axes[1].set(ylabel="Elapsed shell coordinate time / $b$",title="(b) Time from the outer radius")
axes[0].legend(loc="upper left",fontsize=7.5,frameon=False)
for ax in axes:
    ax.set_xlabel("Number coordinate $nb^2$ (increasing inward)",fontsize=8.5)
    ax.spines[["right","top"]].set_visible(False)
    ax.tick_params(labelsize=8)
    ax.title.set_fontsize(9)
    ax.yaxis.label.set_fontsize(8.5)
fig.savefig(Path(__file__).with_name("clocks.pdf"),metadata={"CreationDate":None,"ModDate":None})
