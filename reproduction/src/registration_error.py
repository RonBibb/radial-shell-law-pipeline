"""Check sensitivity of one three-pair shell record to radius-registration errors.

Usage: python src/registration_error.py data/three-pair-optical.json data/registration-centers.json
The twelve proposed center coordinates are H, the six marked radii (inward,
outward at each tag), two transition radii z and w, the scaled density and
enthalpy at z, and the turning-time offset. The exterior mass is fixed.
"""
import argparse
import json
from pathlib import Path

from flint import arb, arb_mat, arb_series, ctx
from sharp_corner_shells import derivative_column, fields_for, observables, roles


def reference():
    m_pre, M_pre, increment = map(arb, (".01", ".1", ".15"))
    inner, outer = (1 - 2 * m_pre).sqrt(), (1 - 2 * M_pre).sqrt()
    mass = m_pre + inner / outer * increment + (inner / outer - 1) * increment**2 / 2
    w, z = arb(".84"), arb(".88")
    density = inner - outer
    enthalpy = density * (1 + (1 / (inner * outer) - 1) / 4)
    return [mass, arb(".25"), arb("1.37"), w, z, arb(".98"), z, w,
            density + enthalpy * (1 / z**4 - 1) / 2, enthalpy / z**4,
            arb(4), arb(0), arb(0)]


def leg_parameters(point, leg):
    return [*point[:3], *(point[i + leg] for i in (3, 5, 7)),
            *point[9:], arb(0), arb(0)]


def select_readings(inward, outward):
    readings = []
    for i in (0, 4, 8):
        readings.extend([*inward[i:i + 2], *outward[i + 2:i + 4]])
    return readings


def leg_jacobian(values, modes, leg):
    columns = []
    for j in range(2, 11):
        values_j = derivative_column(values, modes, j, 128)
        if 3 <= j <= 5:
            for mark in (0, 1):
                columns.append(values_j if mark == leg else [arb(0)] * 12)
        else:
            columns.append(values_j)
    return columns


def readings_and_jacobian(center, box):
    rays, columns = [], []
    for leg in (0, 1):
        values = leg_parameters(box, leg)
        central = leg_parameters(center, leg)
        proposal = [x.mid().str(60, radius=False) for x in central]
        modes = roles(proposal, proposal)
        edges, coefficients, _, _ = fields_for(values)
        assert all(b > 0 for _, b, _ in coefficients)
        # Each repeated edge is the same exact decimal radius because both
        # inclusion widths are exactly zero. The decimal's Arb enclosure
        # can have positive width even when used for both edges.
        assert values[-2] == 0 and values[-1] == 0
        assert edges[0] < edges[1] and edges[2] < edges[3] < edges[4]
        for radius, mode in zip(values[3:6], modes):
            assert all(radius > e for e in edges[:mode])
            assert all(radius < e for e in edges[mode:])
        # The physical-domain checks in observables cover the moving simple
        # turn and both legs of every candidate in this box by subdivision.
        observables([arb_series([v, 0], prec=3) for v in values], modes, True)
        rays.append(observables(central, modes, False))
        columns.append(leg_jacobian(values, modes, leg))
    joined = [select_readings(*pair) for pair in zip(*columns)]
    return select_readings(*rays), arb_mat(list(zip(*joined)))


def check_witness(ref, target, record):
    mass = ref[0] + arb(record["delta_m"])
    exterior = ref[1]
    center = [mass, exterior, *map(arb, record["free_centers"])]
    radius = arb(record["radius"])
    assert len(center) == 14 and radius > 0
    offsets = arb_mat([[arb(0, radius.upper())] for _ in range(12)])
    box = center[:2] + [x + offsets[j, 0] for j, x in enumerate(center[2:])]
    values, jacobian = readings_and_jacobian(center, box)
    def midpoint(matrix):
        return arb_mat([[matrix[i,j].mid() for j in range(12)] for i in range(12)])
    inverse = midpoint(midpoint(jacobian).inv())
    residual = arb_mat([[y - t] for y, t in zip(values, target)])
    identity = arb_mat([[int(i == j) for j in range(12)] for i in range(12)])
    remainder = identity - inverse * jacobian
    norm = max(sum(abs(remainder[i, j]) for j in range(12)).upper() for i in range(12))
    enclosure = -inverse * residual + remainder * offsets
    assert norm < 1 and all(abs(enclosure[i, 0]) < radius for i in range(12))
    root = center[:2] + [v + enclosure[i, 0] for i, v in enumerate(center[2:])]
    def tortoise(r):
        return r + 2 * exterior * (r / (2 * exterior) - 1).log()
    slips = [tortoise(root[i + 1]) - tortoise(root[i]) for i in (3, 5, 7)]
    assert all(abs(s) < arb("0.000002347") for s in slips)
    print("interior-mass change", record["delta_m"], "contraction norm upper", norm.str(9))
    print("signed differences in tortoise radius", *[s.str(12) for s in slips])

    return root


def check_local_branch(ref):
    # Only marks 1 and 2 are at genuine material joins. Density and its
    # first radial derivative agree there. Either limiting derivative of
    # the receiver map can thus be used for the implicit-function test.
    for modes in ([0, 3, 6], [1, 4, 6]):
        columns = [leg_jacobian(ref, modes, leg) for leg in (0, 1)]
        joined = [select_readings(*pair) for pair in zip(*columns)]
        J = arb_mat(list(zip(*joined)))
        mid = arb_mat([[J[i,j].mid() for j in range(12)] for i in range(12)])
        inverse = mid.inv()
        C = arb_mat([[inverse[i,j].mid() for j in range(12)] for i in range(12)])
        identity = arb_mat([[int(i == j) for j in range(12)] for i in range(12)])
        error = identity - C*J
        norm = max(sum(abs(error[i,j]) for j in range(12)).upper() for i in range(12))
        assert norm < arb("1e-8")
        rhs = arb_mat([[-v] for v in derivative_column(ref, modes, 0, 128)])
        approx = C*rhs
        residual = C*(rhs-J*approx)
        radius = max(abs(residual[i,0]).upper() for i in range(12))/(1-norm)
        enclosure = arb_mat([[arb(0, radius.upper())] for _ in range(12)])
        for _ in range(8):
            new = residual + error*enclosure
            enclosure = arb_mat([[enclosure[i,0].intersection(new[i,0])] for i in range(12)])
        solution = approx + enclosure
        slip_slopes = []
        for i in range(3):
            f = 1 - 2*ref[1]/ref[3+i]
            slip_slopes.append((solution[2+2*i,0]-solution[1+2*i,0])/f)
        assert all(42*abs(v)<1 for v in slip_slopes)
        print("join-side assignment", modes, "rank residual upper", norm.str(9),
              "signed slip slopes", *[v.str(8) for v in slip_slopes])


def check_monotonicity(times, error):
    h, rmin = arb("0.00006"), arb(".70")
    bounds = []
    for _, fminus, _, fplus in times[:2]:
        # d(log sqrt(f))/dr_* = M/R^2 < 1/(2 Rmin).
        assert fplus > error and fminus > error
        bounds.append((((fplus-error)/(fminus+error)).log() - h/(2*rmin),
                       ((fplus+error)/(fminus-error)).log() + h/(2*rmin)))
    (L1, U1), (L2, U2) = bounds
    assert L2 > U1
    # If speed increases, the later inner mark has speed >= v0. The measured
    # span from that mark to its outer mark exceeds h on either assignment.
    v0 = (L1/2).tanh()
    w = (L1-U2/2).tanh()
    a, b = times[0][0]-times[1][0], times[1][2]-times[0][2]
    assert 0 < w < v0 < 1
    assert (a-2*error)/(1/v0+1) > h and (b-2*error)/(1/v0-1) > h
    k = (1-v0)/(1+v0)
    excess = b-2*error-k*(a+2*error)-2*h*(1/w-1)
    assert excess > arb("0.00005882")
    print("bounded-slip test, rapidity separation", (L2-U1).str(12),
          "time excess", excess.str(12))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("centers", type=Path)
    args = parser.parse_args()
    ctx.prec, ctx.cap = 256, 10
    raw = json.loads(args.raw.read_text())
    times = [[arb(x)/raw["unit"] for leg in tag["pair"] for x in leg] for tag in raw["tags"]]
    ref = reference()
    target = observables(ref, [0, 3, 6], False)
    assert max(abs(y-z) for y,z in zip(target, sum(times, []))) < arb("4.52e-14")
    records = json.loads(args.centers.read_text())
    assert [r["delta_m"] for r in records] == ["-0.0001", "0.0001"]
    for record in records:
        check_witness(ref, target, record)
    check_local_branch(ref)
    check_monotonicity(times, arb("1.0002e-8"))
    print("PASS two distinct masses at identical ideal readings; monotone speed excluded on the union of the two traversed intervals.")


if __name__ == "__main__":
    main()
