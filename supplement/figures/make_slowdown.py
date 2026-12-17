"""Draw the two certified density laws at a common shortfall in the example."""
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
from flint import arb

evidence = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(evidence / "src"))
import dwell_order_certificate as model

n = np.linspace(1, 2, 701)
eta = arb(1) / 32

def isolated_gap(value):
    q=arb(float(value))
    piece=0 if q<model.L else 2 if q>model.U else 1
    gain=model.upper(q,piece)-model.C(q)+model.d
    return float(1-model.th*(1-eta)*gain/model.d)

distance=np.maximum(np.maximum(1.4-n, n-1.6), 0)/0.4
plateau=float(eta)+(1-float(eta))*distance**2*(3-2*distance)
fig, ax=plt.subplots(figsize=(5.8,2.4))
ax.plot(n,[isolated_gap(x) for x in n],color="#164f6b",lw=2.0,label="Isolated minimum")
ax.plot(n,plateau,color="#a64b17",lw=2.0,ls="--",label="Extended minimum")
ax.set(xlim=(1,2),ylim=(0,1.05),xlabel=r"Compression coordinate $n=R^{-2}$",
       ylabel=r"Density shortfall $g/d_0$")
ax.spines[['top','right']].set_visible(False)
ax.legend(loc="upper center",frameon=False,ncol=2,fontsize=9,handlelength=2.2)
fig.tight_layout(pad=0.5)
fig.savefig(Path(__file__).with_name("slowdown.pdf"),
            metadata={"Creator":"Matplotlib","CreationDate":None,"ModDate":None})
