"""Replay the four-node exclusion for the near-saturation shell (python-flint).
Install this file alongside causal_tags_forward.py and kinetic_certificate.py.
Densities are expressed as 4*pi*sigma. Radii and masses use launch-radius units.
"""
from itertools import combinations
from flint import arb, ctx
import causal_tags_forward as model


def reachable_piece(left, right, piece):
    """Verify Q>0 on the open leg between the sampled radii, including joins."""
    todo = [(arb(left), arb(right), 0)]
    while todo:
        a, b, depth = todo.pop()
        if model.Q(a.union(b), piece) > 0:
            continue
        assert depth < 30
        mid = (a + b) / 2
        todo.extend([(a, mid, depth + 1), (mid, b, depth + 1)])


def main():
    ctx.prec = 192
    model.soft = arb('.001')
    model.hard = 1 - model.soft
    # The inner reflected orbit is the near-saturation example in the article.
    reachable_piece('.72', '.84', 2)
    reachable_piece('.84', '.88', 1)
    reachable_piece('.88', '1', 0)
    m = arb('.20')
    gap = model.M - m
    assert model.m < m < model.M
    radii = [arb(text) for text in ['.87', '.86', '.83', '.72']]
    n = [1 / r**2 for r in radii]
    boosts = [model.B(r, k) for r, k in zip(radii, (1, 1, 2, 2))]
    rho = [2 * gap / (r**2 * (b + (b**2 + 2 * gap / r).sqrt()))
           for r, b in zip(radii, boosts)]
    for i, j, k in combinations(range(4), 3):
        middle_fraction = (rho[j] - rho[i]) / (rho[k] - rho[i])
        assert (n[j]**2 - n[i]**2) / (n[k]**2 - n[i]**2) < middle_fraction
        assert middle_fraction < (n[j] - n[i]) / (n[k] - n[i])
    # Monotonicity of s bounds its left value by the preceding mean.
    left_bound = (rho[1] - rho[0]) / (n[1] - n[0])
    # Monotonicity of s/n bounds the integral on the following cell above.
    right_bound = 2 * n[2] * (rho[3] - rho[2]) / (n[3]**2 - n[2]**2)
    a, b = n[1:3]
    switch = b * left_bound / right_bound
    assert a < switch < b
    minimum = left_bound * (switch - a) + right_bound * (b**2 - switch**2) / (2 * b)
    actual = rho[2] - rho[1]
    assert minimum > actual > 0
    print('Reference and tested interior mass:', model.m.str(18), m.str(18))
    print('Strict chord inequalities passed: 8/8')
    print('Middle density increment:', actual.str(16))
    print('Lower bound from shared slopes:', minimum.str(16))
    print('Strict excess:', (minimum - actual).str(16))
    print('PASS: thermodynamic incompatibility on the sampled band.')


if __name__ == '__main__':
    main()
