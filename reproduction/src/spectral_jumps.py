"""Separate contributions to an observed curvature break from the shell material and the rest frequency."""
from flint import arb as F,arb_series as S,ctx
import sys
from causal_tags_forward import M,m,one,B,state
from full_phase_forward import jets
ctx.prec=240
def run():
    for rr,ki,ko,dc in [('.84',2,1,-1),('.88',1,0,1),('.92',0,0,0)]:
        R=F(rr);D,h=state(R,ki);E=D*R**2;f=1-2*M/R;beta=B(R,ki);speed=(beta**2-f).sqrt()
        for label,alpha,vary in [('fixed','0',False),('variable','0',True),('curved','.9',True)]:
            A=F(alpha)
            def H(r,outer):
                h0=F('1.37') if not vary else F('1.2')+F('.13')*(11*r).sin()
                return h0+(A*(r-R)**2 if outer else 0)
            HH=H(R,False)
            J=[]
            for sign in (-1,1):
                fv=HH*(beta+sign*speed);values=[]
                for k,outer in [(ki,False),(ko,True)]:
                    rc,vc=jets(R,sign*speed,k,2);r=S(rc,prec=3);v=S(vc,prec=3)
                    freq=H(r,outer)*((1-2*M/r+v*v).sqrt()+v)
                    values.append(2*freq[2])
                J.append(sign*(values[1]-values[0])/fv**3)
            even=(J[0]+J[1])/2;odd=(J[1]-J[0])/2
            expected=-speed/HH**2*((M-m)/E**2+1/(2*R))*4*h*dc
            chemical=speed**2/HH**3*2*A
            assert abs(even-expected)<F('1e-40') and abs(odd-chemical)<F('1e-40')
            print(rr,label,'normalized inward/outward curvature jumps, mechanical even & emitter odd terms',
                  [x.str(12) for x in J+[even,odd]])
    print('PASS both matter jumps and a purely intrinsic carrier curvature feature; independent geodesic time-jet comparison')
if __name__=='__main__':run()
