"""Render figures from the companion archive. Argument: extracted archive directory."""
from pathlib import Path
import json,re,sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
base=Path(sys.argv[1]);data=base/'data';dest=Path(__file__).resolve().parent
def read(name):return json.loads((data/name).read_text())
def value(x):return float(re.search(r'[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?',str(x),re.I)[0])
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42,'axes.labelsize':9})
navy='#18475E';orange='#AF5318';teal='#137A72'
raw=read('receiver-spectrum.json');s=raw['unit'];b=np.array(raw['bins'])/s
u=np.r_[0,b[:,0]];freq=np.r_[b[0,1],b[:,4]]
five=read('five-stable-line.json');truth=read('five-truth.json')
M = value(truth['M'])
rt = value(truth['rt'])
ut = value(read('independent-proper-time.json')['turn'])
offset=ut-(4-rt-2*M*np.log(rt/(2*M)-1))
fig,ax=plt.subplots(1,2,figsize=(7.25,2.95),layout='constrained')
ax[0].plot(u,freq,color=navy,lw=1.8,label='Continuous record')
p=np.array([t['pair'] for t in five['tags']])/five['unit']
for i, (marker,color,label) in enumerate([('o',orange,'Inward'),('s',teal,'Outward')]):
    chosen = [0,2,4]
    ax[0].scatter(p[chosen,i,0]+offset,p[chosen,i,1],s=23,marker=marker,zorder=3,color=color,label=label)
    ax[0].scatter(p[[1,3],i,0]+offset,p[[1,3],i,1],s=15,marker=marker,zorder=3,facecolors='white',edgecolors=color)
ax[0].axvline(ut,color='0.46',ls=':',lw=1)
ax[0].text(ut+.07,.755,'turn',rotation=90,color='0.34',fontsize=8)
ax[0].set(xlabel='Receiver time $U$',ylabel='Received line frequency $F$',title='(a) One line on both legs')
ax[0].legend(frameon=False,fontsize=7,loc='upper left')
six=np.array([[value(v) for v in t] for t in read('six-truth.json')['tags']])
pstar=value(truth['interior'][0][2]);rhos=six[-1,1]+pstar-six[-1,2]
rho=np.linspace(min(six[:,1]),max(six[:,1]),300)
ax[1].plot(rho,np.minimum(pstar,pstar+rho-rhos),color=navy,lw=1.8,label='Generating law')
ax[1].scatter(six[:,1],six[:,2],s=25,facecolors='white',edgecolors=teal,zorder=3,label='Withheld states')
ax[1].scatter([rhos],[pstar],marker='x',s=38,color=orange,zorder=4,label='Material transition')
ax[1].set(xlabel=r'Surface density $4\pi\sigma$',ylabel=r'Pressure $4\pi p$',title='(b) Withheld material stresses')
ax[1].legend(frameon=False,fontsize=7,loc='lower right')
for a in ax:a.grid(axis='y',alpha=.16);a.xaxis.set_major_locator(MaxNLocator(6))
fig.savefig(dest/'emission.pdf',bbox_inches='tight');plt.close(fig)
logs=base/'expected'
def cols(path,marker,offset):
 rows=[]
 for l in path.read_text().splitlines():
  if l.startswith(marker):
   tail=l[len(marker):].strip()
   t=int(tail.split()[offset]); nums=[value(z) for z in re.findall(r'\[([^\]]+)\]',tail)]
   rows.append((t,nums[1]))
 return np.array(rows)
pr=cols(logs/'caps.log','dwell L, sharp J bracket, maximum fractional enthalpy deficit bracket',0)
rec=cols(logs/'remote_uncertain.log','delta and eta errors, remote wait, certified sharp worst j bracket',2)
unperturbed=cols(dest/'exact_receiver.log','receiver wait, sharp j bracket',0)
fig,a=plt.subplots(figsize=(6.4,3.05),layout='constrained')
a.semilogy(pr[:,0],pr[:,1],'o-',color=navy,label='Exact source, proper clock')
a.semilogy(unperturbed[:,0],unperturbed[:,1],'^-.',color=teal,label='Exact source, receiver clock')
a.semilogy(rec[:,0],rec[:,1],'s--',color=orange,label='Uncertain source, receiver clock')
floor_line=next(line for line in (logs/'remote_uncertain.log').read_text().splitlines() if line.startswith('joint corner infinite-wait softness floor'))
a.axhline(value(floor_line),lw=.8,ls=':',color=orange)
a.set(xlabel='Elapsed time on the indicated clock',ylabel='Upper bound on integrated softness $J$')
a.grid(axis='y',alpha=.18);a.legend(fontsize=8,frameon=False)
fig.savefig(dest/'dwell.pdf',bbox_inches='tight')
