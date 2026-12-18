"""Check the outer energy condition and density separation for the complete-motion example.

The source states at R=b=1 and the previously certified mass-width bracket are
inputs, not recalculated here. All intermediate numerical operations use balls.
"""
from flint import arb, ctx
ctx.prec = 160
one = arb(1)
pre_inner = (one - 2 * arb('.01')).sqrt()
pre_outer = (one - 2 * arb('.1')).sqrt()
impact = arb('.15')
exterior = arb('.1') + impact
reference = arb('.01') + pre_inner / pre_outer * impact + (pre_inner / pre_outer - 1) * impact**2 / 2
gap = exterior - reference
energy = pre_inner - pre_outer
ratio = ((one / (pre_inner * pre_outer)) - 1) / 4
boost = gap / energy - energy / 2
inner_boost = boost + energy
shape = inner_boost * (1 + 4 * ratio)
offset = arb(0).union(arb('.000736632373'))
alt_gap = gap + offset
alt_inner_boost = (boost**2 + 2 * alt_gap).sqrt()
alt_ratio = (shape / alt_inner_boost - 1) / 4
assert alt_ratio > arb('.03202') and alt_ratio < arb('.03236')
print('M, m_ref, E, B at R=1:', *(v.str(15) for v in (exterior,reference,energy,boost)))
print('outer p/sigma on the entire mass bracket:', alt_ratio.lower().str(16), alt_ratio.upper().str(16))
print('outer strict DEC and positive pressure:',alt_ratio > 0,alt_ratio < 1)

# Isolate the limiting offset itself. At fixed B and R, use the rationalized
# identity E_lowmass-E_highmass = 2 (m_high-m_low)/(D_lowmass+D_highmass).
end = arb('.000736632370').union(arb('.000736632373'))
end_inner_boost = (inner_boost**2 + 2 * end).sqrt()
relative_energy_difference = 2 * end / ((end_inner_boost + inner_boost) * energy)
print('extreme comoving surface-energy difference relative to original at launch:',
      relative_energy_difference.str(12))
print('fractional sensitivity of gap to E at reference:', (inner_boost * energy / gap).str(15))
assert relative_energy_difference > arb('.009') and relative_energy_difference < arb('.011')
