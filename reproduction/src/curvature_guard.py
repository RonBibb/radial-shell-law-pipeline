"""Validate a finite one-sided smooth optical background bound on every smooth part of the reference bounce."""
from causal_tags_forward import B,M,one
from full_phase_forward import signal,jets
from flint import arb as F,arb_series as S
def run():
    mx=F(0)
    for low,hi,k in [(F('.71361'),F('.84'),2),(F('.84'),F('.88'),1),(F('.88'),one,0)]:
        for j in range(1200):
            r=(low+(hi-low)*j/1200).union(low+(hi-low)*(j+1)/1200)
            Q=B(r,k)**2-1+2*M/r
            if Q<0:continue
            v=max(F(0),Q.lower()).sqrt().union(max(F(0),Q.upper()).sqrt())
            for s in (-1,1):
                R,V=jets(r,s*v,k,3)
                rate=signal(S(R,prec=4),S(V,prec=4))
                mx=max(mx,(6*abs(rate[3])).upper())
    print('maximum certified absolute third optical derivative on smooth pieces',mx.str(14))
    assert mx<5
    print('PASS optical smooth-piece bound K=5 on both legs outside the two material transitions')
if __name__=='__main__':run()
