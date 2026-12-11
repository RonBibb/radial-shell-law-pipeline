"""Directed inversion of the opposite (fastest-flight) edge of a timed arrival."""
from flint import arb as F
from early_arrival import Earliest
import sys

def run(table, targets):
    case = Earliest(table)
    for target_text in targets:
        target = F(target_text)
        lo, hi = F('1e-24'), F('.25')
        assert case.flight(lo,128) > target > case.flight(hi,128)
        for i in range(30):
            mid = (lo*hi).sqrt()
            clock = case.flight(mid,128)
            if clock.contains(target):
                clock = case.flight(mid,256)
            if clock > target:
                lo = mid
            elif clock < target:
                hi = mid
            else:
                break
            if hi/lo-1 < F('.00003'):
                break
        assert hi/lo-1 < F('.0002')
        before, after = case.flight(hi,256), case.flight(lo,256)
        assert before < target < after
        print('T, bounding j_lo j_hi, bounding earliest times T(hi) T(lo)',target_text,lo.str(13),hi.str(13),before.str(11),after.str(11))
    print('PASS sharp lower edge for finite measured arrival; stable launch by closure')
if __name__ == '__main__':
    run(sys.argv[1],sys.argv[2:])
