"""Build near-saturation data with the middle reading away from the material join.
Runs the common three-pair interval inverse on radius-free records. Keep results
separate from special exact rigidity. python-flint, alongside four_pair_forward
and three_pair_bounds, use reproduction/src on the Python import path.
"""
import json
from pathlib import Path
import sys
from flint import arb, ctx
from four_pair_forward import inner_clock
from kinetic_certificate import panel_integral
import causal_tags_forward as model
from three_pair_bounds import search

def generate(slack, middle, destination):
    model.soft=arb(slack)
    model.hard=1-model.soft
    hi = model.last
    for j in range(1,150):
        lo=model.last-arb(j)/500
        if model.Q(lo,2)<0:
            break
        hi=lo
    assert lo>2*model.M and model.Q(lo,2)<0<model.Q(hi,2)
    for _ in range(150):
        mid=(lo+hi)/2
        value=model.Q(mid,2)
        if value>0: hi=mid
        elif value<0: lo=mid
        else: break
    turn=lo.union(hi)
    t=panel_integral(inner_clock(turn),arb(0),(model.last-turn).sqrt(),2048)
    start=model.last
    carrier=arb('1.37')
    unit=10**12
    data=[]
    for text in ('.85',middle,'.98'):
        r=arb(text)
        ends=[model.switch,r] if start<model.switch<r else [r]
        for end in ends:
            piece=1 if end.mid()<=model.switch.mid() else 0
            def dt(x):
                return model.B(x,piece)/((1-2*model.M/x)*model.Q(x,piece).sqrt())
            t+=panel_integral(dt,start,end,1024)
            start=end
        f=1-2*model.M/r
        boost=model.B(r,piece)
        v=model.Q(r,piece).sqrt()
        x=r+2*model.M*(r/(2*model.M)-1).log()
        def packed(val):
            k=round(float(val.mid())*unit)
            assert abs(val-arb(k)/unit)<arb('2e-12')
            return k
        data.append({'pair':[[packed(4+sign*t-x),packed(carrier*(boost+sign*v))] for sign in (-1,1)]})
    destination.write_text(json.dumps({'unit':unit,'frequency_error':'2e-12','timing_error':'2e-12','tags':data},indent=2)+'\n')
    return turn

if __name__=='__main__':
    ctx.prec=192
    root=Path(sys.argv[1]);root.mkdir(exist_ok=True,parents=True)
    for slack,mark in [('0','.88'),('0','.87'),('.001','.88'),('.001','.87'),('.01','.87'),('.05','.87'),('.01','.89')]:
        file=root/f'slack-{slack[1:]}-middle-{mark[1:]}.json'
        turn=generate(slack,mark,file)
        print('Generated',file,'turn',turn.str(14),flush=True)
        try:
            lo,hi=search(file,'1e-8',panels=256,steps=23)
            print('cuts',lo.str(10),hi.str(10),'width',(hi-lo).str(10),'fraction true mass',((hi-lo)/model.m).str(7),flush=True)
        except (AssertionError,ValueError) as exc:
            print('Unresolved cut',type(exc).__name__,str(exc),flush=True)
