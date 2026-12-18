"""Draw the two mass exclusions. Run with the extracted reproduction archive as argument."""
import re
import sys
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from flint import arb, arb_series, ctx
from scipy.optimize import brentq

archive = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(archive / "src"))
import causal_tags_forward as model

ctx.prec = 192
model.soft = arb(".001")
model.hard = 1 - model.soft
mass = float(model.m)
exterior_mass = float(model.M)
reference_gap = exterior_mass - mass
turn_log = (archive / "expected/near_saturated_001.log").read_text()
turn = float(re.search(r"experimental labels \[([0-9.]+)", turn_log)[1])
width_log = (archive / "expected/complete_mass_bracket.log").read_text()
bounds = re.search(r"width strictly between ([0-9.]+) and ([0-9.]+)", width_log)
width = (float(bounds[1]) + float(bounds[2])) / 2

# Plot the exact material bounds clipped to this mass window. Numerical
# evaluations are for display only. The independent certificate gives the width.
window = (-1.5, 1.5)  # 1000*(m-m_ref), with masses in launch-radius units
def allowed_slice(radius, piece):
    r = arb_series([arb(radius), 1], prec=2)
    boost_series = model.B(r, piece)
    boost = float(boost_series[0])
    A = boost + 2 * radius * float(boost_series[1])
    Dref = np.sqrt(boost*boost + 2 * reference_gap / radius)
    cref = (0.999, 0.001, 1.0)[piece]

    def slope(dm):
        D = np.sqrt(boost*boost + 2 * (reference_gap - dm/1000) / radius)
        diff = -2 * dm / (1000 * radius * (D + Dref))
        factor = A*A*boost*(D+Dref)/(D*D*Dref*Dref) + A*A/(D*Dref) + 3 + 12*cref
        assert A + 3*D > 0
        return cref - diff*factor/(4*(A+3*D))

    lo, hi = window
    if slope(lo) < 0:
        lo = brentq(slope, lo, 0)
    if slope(hi) > 1:
        hi = brentq(lambda d: slope(d) - 1, 0, hi)
    return lo, hi

fig, (cuts, slopes) = plt.subplots(1, 2, figsize=(7.05, 3.05), layout="constrained")
navy, teal, orange = "#174560", "#047b71", "#b24b15"
for start, stop, piece in [(turn,.84,2),(.84,.88,1),(.88,1,0)]:
    radii = np.linspace(start, stop, 141)
    low, high = np.array([allowed_slice(r,piece) for r in radii]).T
    cuts.fill_between(radii, low, high, color="#b7ded7", linewidth=0)
    cuts.plot(radii, low, color=teal, lw=1.4)
    cuts.plot(radii, high, color=teal, lw=1.4)
cuts.axhline(0, color=navy, ls=(0,(4,2)), lw=1.0, label="Whole-band endpoints")
cuts.axhline(-1000*width, color=navy, ls=(0,(4,2)), lw=1.0)
for join in (.84,.88):
    cuts.axvline(join, color=".4", lw=.6, ls=":")
cuts.set(xlim=(turn,1), ylim=window, xticks=[.72,.80,.84,.88,1.0], xlabel="Radius $R/b$",
         ylabel=r"$10^3(m-m_{\rm ref})/b$", title="(a) Masses allowed at each radius")
cuts.legend(frameon=False, fontsize=7, loc="lower right")
radii = [arb(str(r)) for r in (.87,.86,.83,.72)]
n = np.array([float(1/r**2) for r in radii])
rho = []
gap = model.M - arb(".20")
for r, piece in zip(radii,(1,1,2,2)):
    B = model.B(r,piece)
    rho.append(float(2*gap/(r*r*(B+(B**2+2*gap/r).sqrt()))))
a, b = n[1:3]
u = (rho[1]-rho[0])/(n[1]-n[0])
v = 2*b*(rho[3]-rho[2])/(n[3]**2-b*b)
mean = (rho[2]-rho[1])/(b-a)
coord = np.linspace(a,b,301)
lower = np.maximum(u,v*coord/b)
assert np.trapezoid(lower,coord) - (rho[2]-rho[1]) > 5.11e-5
slopes.fill_between(coord,lower,mean,where=lower>mean,interpolate=True,color="#f3cdb0")
slopes.fill_between(coord,lower,mean,where=lower<mean,interpolate=True,color="#baded8")
slopes.plot(coord,lower,color=navy,lw=1.9,label="Required lower envelope")
slopes.axhline(mean,color=orange,ls="--",lw=1.4,label="Assigned mean slope")
slopes.set(xlim=(a,b), xlabel=r"Number coordinate $nb^2$", ylabel=r"$\mathrm{d}(4\pi b\sigma)/\mathrm{d}(nb^2)$",
           title="(b) Incompatible four-pair mass")
slopes.legend(frameon=False,fontsize=7,loc="upper left")
for ax in (cuts,slopes):
    ax.spines[["top","right"]].set_visible(False)
    ax.tick_params(labelsize=8)
    ax.title.set_fontsize(9.5)
    ax.xaxis.label.set_fontsize(9)
    ax.yaxis.label.set_fontsize(9)
fig.savefig(Path(__file__).with_name("constraints.pdf"),metadata={"CreationDate":None,"ModDate":None})
