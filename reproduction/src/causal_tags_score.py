import sys,json
from pathlib import Path
from flint import arb as F,ctx
ctx.prec=240
def b(x):return F(x[0]).union(F(x[1]))
def run(tfile,rfile):
    t=json.loads(Path(tfile).read_text());raw=json.loads(Path(rfile).read_text())
    for name,obj in raw.items():
        for k in ('M','m'):assert b(obj[k]).contains(F(t[k])),(name,k,obj[k],t[k])
        for kk,tag in zip(obj['R'],t['tags']):assert b(kk).contains(F(tag[0]).mid()) or abs(b(kk)-F(tag[0]))<F('1e-16')
        for k,tag in zip(obj['interior'],t['interior']):
            for val,tr in zip(k,tag[1:]):assert b(val).contains(F(tr)),(name,val,tr)
        if obj['carrier']:assert b(obj['carrier']).contains(F(t['carrier']))
        print(name,'interior mass range, full widths at withheld radii (4pi density & pressure)',obj['m'],
              [[float(2*b(k).rad()) for k in row] for row in obj['interior']])
    print('PASS true internal and external masses and both unobserved causal material states enclosed')
if __name__=='__main__':run(*sys.argv[1:])
