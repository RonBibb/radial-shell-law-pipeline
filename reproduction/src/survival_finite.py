"""Bisection of sharp one-shot dwell caps using outward proper-time quadrature."""
import sys
from flint import arb as F
from critical_survival import Survival
def main(fn,deadlines):
    case=Survival(fn)
    for arg in deadlines:
        goal=F(arg)
        # Start in validated common domain; log bisection preserves relative resolution.
        lo,hi=F('1e-13'),F('.3')
        assert case.flight(lo,96)>goal>case.flight(hi,96)
        for i in range(28):
            j=(lo*hi).sqrt()
            tm=case.flight(j,96)
            if tm>goal:lo=j
            elif tm<goal:hi=j
            else:
                tp=case.flight(j,192)
                if tp>goal:lo=j
                elif tp<goal:hi=j
                else:break
            if hi/lo-1<F('.00002'):break
        print('dwell L, sharp J bracket, maximum fractional enthalpy deficit bracket',arg,lo.str(13),hi.str(13),(1-(-lo).exp()).str(13),(1-(-hi).exp()).str(13),'relative bracket', (hi/lo-1).str(7))
        assert hi/lo-1<F('.0001')
    print('PASS finite sharp survival caps, endpoint times straddle the dwell')
if __name__=='__main__':main(sys.argv[1],sys.argv[2:])
