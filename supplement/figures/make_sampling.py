"""Plot the three exact designs of Section 7.1. Pass the extracted archive root.

The plotted numbers are the rounded values in the article. The label for the
diameter uses the percentage in Section 7.1. No interval bounds are recomputed.
The singleton claims use Theorem 6 and Corollary 7. For the entire second row
see Supplement Section 2.4 and the full check in verify_displaced_mass.py.
"""
from pathlib import Path
import sys
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

archive = Path(sys.argv[1])
truth = json.loads((archive / 'data/five-truth.json').read_text())
receipt = (archive / 'expected/check_shifted_lower_endpoint.log').read_text()
assert '0.177221045445752' in truth['m']
assert '0.0231091539000' in receipt and '0.0231091540000' in receipt
lower, generator = 0.023109154, 0.177221045445753

ink, green, rust = '#182f42', '#006358', '#963908'
plt.rcParams.update({'pdf.fonttype':42, 'font.family':'DejaVu Sans',
                     'font.size':9, 'text.color':ink, 'xtick.color':ink,
                     'axes.labelcolor':ink, 'axes.edgecolor':ink})
fig = plt.figure(figsize=(6.48, 1.86))
ax = fig.add_axes([.36,.28,.62,.55])
ax.set(xlim=(0,.2),ylim=(-.5,2.5),yticks=[])
ax.set_xticks([0,.05,.10,.15,.20],['0','0.05','0.10','0.15','0.20'])
ax.tick_params(axis='x',length=3,pad=3)
ax.spines[['left','right','top']].set_visible(False)
ax.set_xlabel(r'Compatible interior mass  $m/b$',labelpad=3)
ax.axvline(generator,ls=(0,(2,2)),color='#536c7d',lw=.85,zorder=0)
ax.text(generator,2.66,'0.17722',ha='center',va='bottom',color=green,weight='bold')
ax.text(lower,1.32,'0.02311',ha='center',va='bottom',color=rust)
ax.plot([generator,generator],[2,0],ls='none',marker='D',ms=6.2,color=green)
ax.plot([lower,generator],[1,1],lw=3.4,marker='o',ms=6.8,color=rust)
ax.text(.10,1.32,r'86.96% of $m_{\mathrm{ref}}$',va='bottom',ha='center',color=rust,fontsize=8.2)
def label(x,y,txt,**style):
    ax.text(x,y,txt,transform=ax.get_yaxis_transform(),va='center',ha='left',**style)

label(-.564,2.87,'Paired radii  $R/b$',weight='bold')
for i,arr in enumerate(['0.85, 0.88, 0.98','0.85, 0.89, 0.98','0.85, 0.86, 0.89, 0.98']):
    label(-.564,2-i,arr)
fig.savefig(Path(__file__).with_name('sampling.pdf'),metadata={'CreationDate':None})
