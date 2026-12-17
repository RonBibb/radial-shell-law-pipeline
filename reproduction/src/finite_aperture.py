"""Transfer of the four-pair exclusion to a specified finite direct aperture.
Units are those of the original four-pair test. Use in the same directory as
four_pair_inverse.py, with the archived reproduction/src on the Python path.
"""
from flint import arb, ctx
from pathlib import Path
import sys
from four_pair_inverse import test


def main(path):
    ctx.prec=192
    rmin=arb('.70')
    vmax=arb(1)/3
    hmax=arb(2)  # Rest frequency H, in the receiver's normalized frequency unit.
    ell=arb('.0005')  # Upper bound on impact parameter in launch-radius units.
    cmin=(1-(ell/rmin)**2).sqrt()
    bmax=(1+vmax**2).sqrt()
    # Each outgoing photon reaches infinity for ell/rmin < 1. For the whole
    # trajectory its static-frame direction cosine exceeds cmin.
    time=ell**2/(rmin*cmin*(1+cmin))
    frequency=hmax*(bmax+vmax)**2*vmax*ell**2/(rmin**2*(1+cmin))
    # A raw rounded synthetic file is within 2e-12 of the radial observables.
    # If the true observed event and a rival matching it both use allowed
    # directions, their respective radial equivalents differ by at most twice
    # these ceilings. Each experimental error may be used on each side.
    per_reading=arb('1e-7')
    radial_box=arb('1e-6')
    assert 2*time+2*per_reading+arb('2e-12')<radial_box
    assert 2*frequency+2*per_reading+arb('2e-12')<radial_box
    # Forward benchmark belongs to the assumed class; derived independently of inverse.
    import json
    truth=json.loads((Path(path).with_name('four-pair-truth.json')).read_text())
    assert arb(truth['H']) < hmax
    for node in truth['nodes']:
        r,b=arb(node['radius']),arb(node['boost'])
        assert r>=rmin and (b*b-(1-2*arb(truth['M'])/r)).sqrt()<vmax
    assert all(z>0 for z in test(path,'1e-6',arb('.1999').union(arb('.2001')),False))
    print('Upper bound on extra travel time per ray:',time.str(12))
    print('Upper bound on absolute frequency shift per ray:',frequency.str(12))
    print('PASS four-pair exclusion for the stated common finite-aperture and error class.')


if __name__=='__main__':
    main(sys.argv[1])
