"""Generate the six unlabelled synthetic angular line packets and independent withheld truth."""

import json, sys
from pathlib import Path
from flint import arb as A, arb_series as S, ctx
from registration_error import reference, leg_parameters

from sharp_corner_shells import fields_for, observables, roles
from flash_transfer import delay_direct

ctx.prec = 256
ctx.cap = 10
p = reference()
unit = 10**14
increment = A(".0025")


def scaled(x):
    val = int((x * unit).mid().floor().unique_fmpz())
    assert abs(x - A(val) / unit) < A("2e-14")
    return val


def main(folder):
    folder.mkdir(parents=True, exist_ok=False)
    _, _, fields, _ = fields_for(p)
    raw = []
    truth = []
    onsets = observables(p, [0, 3, 6], False)
    order_times = sorted(onsets[::2], key=float)
    min_gap = min(b - a for a, b in zip(order_times, order_times[1:]))
    # All outward photons in this synthetic angular pattern obey l/R<=.45.
    # Bound the full arrival spread using f<=1. This also tests that a single
    # spatially unresolved receiver can separate the six entire packets.
    cap = A(".45")
    cosine = (1 - cap**2).sqrt()
    longest = max(p[3:6]) * cap**2 / (cosine * (1 + cosine))
    assert min_gap > longest and min_gap > A(".326")
    print(
        "maximum packet span <",
        longest.upper().str(10),
        "minimum onset spacing >",
        min_gap.lower().str(10),
    )
    for i in range(3):
        R = p[3 + i]
        M = p[1]
        H = p[2]
        E, f, B = fields(R, (0, 3, 6)[i])
        v = (B * B - f).sqrt()
        for sign in (-1, 1):
            V = sign * v
            J0 = 1 / (H * (B + V))
            offset = onsets[4 * i + (2 if sign == 1 else 0)]
            Aeff = abs(V) / H
            series = []
            for j in range(4):
                y = j * increment / Aeff
                assert 2 * y - f * y**2 < cap**2
                U = offset + R * delay_direct(y, 2 * M / R, 256)
                J = J0 + sign * j * increment
                series.append([scaled(U), scaled(J)])
            raw.append(series)
            truth.append(
                {
                    "R": R.mid().str(25, radius=False),
                    "M": M.mid().str(25, radius=False),
                    "H": H.mid().str(25, radius=False),
                    "V": V.mid().str(25, radius=False),
                    "g": (M / R**2).mid().str(25, radius=False),
                }
            )
    order = [5, 0, 3, 4, 1, 2]
    record = {"unit": unit, "step_J": "0.0025", "packets": [raw[i] for i in order]}
    (folder / "flash-packets.json").write_text(json.dumps(record, indent=2) + "\n")
    (folder / "flash-withheld.json").write_text(
        json.dumps([truth[i] for i in order], indent=2) + "\n"
    )


def compare(R, k, sgn):
    M, H = p[1], p[2]
    r = S([R, 1], prec=4)
    E, f, B = fields_for(p)[2](r, k)
    V = sgn * (B * B - f).sqrt()
    # Emission persists at the same intrinsic line across successive proper
    # times. Following its central ray traces a different boundary of the
    # support from the angular image of the common onset.
    J = 1 / (H * (B + V))
    dU = (B / V - 1) / f
    s = J.derivative() / dU
    c = s.derivative() / dU
    if s[0].contains(0):
        return
    gfake = -2 * c[0] / s[0]
    g = M / R**2
    angle_s = V[0] / (H * R)
    print(
        "R,leg",
        R.str(4),
        sgn,
        "true g",
        g.str(12),
        "angular slope",
        angle_s.str(12),
        "radial slope",
        s[0].str(12),
        "radial apparent g",
        gfake.str(12),
    )
    assert not g.overlaps(gfake) and not angle_s.overlaps(s[0])


def compare_radial_rivals(folder):
    """Check the two exact radial rivals against the added spectral tracks."""
    packets = json.loads((folder / "flash-packets.json").read_text())
    states = json.loads(
        (
            Path(__file__).resolve().parents[1] / "data/registration-centers.json"
        ).read_text()
    )
    expected = observables(p, [0, 3, 6], False)
    # Each rival has exactly these radial onset times. Identify its matching
    # packet by that time alone; no angular step or withheld state is used.
    assigned = {}
    for k, packet in enumerate(packets["packets"]):
        t0 = A(packet[0][0]) / packets["unit"]
        times = [i for i, t in enumerate(expected[::2]) if abs(t0 - t) < A("1e-6")]
        assert len(times) == 1 and times[0] not in assigned
        assigned[times[0]] = k
    assert len(assigned) == 6
    for state in states:
        radius = A(state["radius"])
        full = [
            p[0] + A(state["delta_m"]),
            p[1],
            *[A(v) + A(0, radius.upper()) for v in state["free_centers"]],
        ]
        # The published Krawczyk inclusion places the exact 12-reading
        # witness strictly inside this same box. Enclose the WHOLE box.
        budget_counts = []
        for et, ej in [
            ("1e-10", "1e-12"),
            ("1e-8", "1e-10"),
            ("1e-7", "1e-9"),
            ("1e-6", "1e-8"),
        ]:
            count = 0
            for leg in (0, 1):
                par = leg_parameters(full, leg)
                guess = [v.mid().str(60, radius=False) for v in par]
                modes = roles(guess, guess)
                edges, _, fields, _ = fields_for(par)
                for tag, k in enumerate(modes):
                    R = par[3 + tag]
                    assert all(R > e for e in edges[:k]) and all(
                        R < e for e in edges[k:]
                    )
                    _, f, B = fields(R, k)
                    amplitude = (B**2 - f).sqrt() / par[2]
                    raw = packets["packets"][assigned[2 * tag + leg]]
                    times = [A(row[0]) / packets["unit"] for row in raw]
                    levels = [A(row[1]) / packets["unit"] for row in raw]
                    for j in (1, 2, 3):
                        y = (
                            abs(levels[j] - levels[0]) + A(0, 2 * A(ej).upper())
                        ) / amplitude
                        delay = R * delay_direct(y, 2 * par[1] / R, 64)
                        count += int(abs(delay - (times[j] - times[0])) > 2 * A(et))
            budget_counts.append(count)
            print(
                "rival",
                state["delta_m"],
                "time and reciprocal-frequency errors",
                et,
                ej,
                "excluded crossings",
                count,
                "of 18",
            )
        assert (
            budget_counts[0] == 18
            and budget_counts[1] >= 11
            and budget_counts[2] >= 3
            and budget_counts[3] == 0
        )
    print(
        "PASS additional line tracks exclude both specified radial rivals at the first three budgets."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main(Path(sys.argv[1]))
    compare_radial_rivals(Path(sys.argv[1]))
    for sign in (-1, 1):
        compare(A(".91"), 4, sign)
    print("PASS isolated flash generator and continuing-emission control.")
