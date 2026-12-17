"""Enclose shell geometry from four early samples of an isolated instantaneous flash."""

import argparse, json
from pathlib import Path
from math import comb
from flint import arb as A, arb_mat as Mat, ctx
from flash_transfer import coefficients, derivative, evaluate

ctx.prec = 192
ctx.cap = 10
ORDER = 32
COEF = coefficients(ORDER)
DCOEF = [derivative(p) for p in COEF]
MOM = [
    [
        sum((-1) ** (k - j) * comb(k, j) * j**n for j in range(k + 1))
        for n in range(1, ORDER + 1)
    ]
    for k in range(1, 4)
]


def sym(v):
    return A(0, abs(v).upper())


def rat_bounds(readings, step, et, ej, rmax, Amin):
    sign = 1 if readings[1][1] > readings[0][1] else -1
    dx = [
        abs(sign * (row[1] - readings[0][1]) - j * step) + 2 * ej if j else A(0)
        for j, row in enumerate(readings)
    ]
    assert all(sign * (readings[j + 1][1] - readings[j][1]) > 2 * ej for j in range(3))
    ymax = (3 * step + max(v.upper() for v in dx)) / Amin
    assert ymax < A(".4") and 2 * ymax < 1
    L = rmax / (Amin * (1 - 2 * ymax) ** A("1.5"))
    uobs = [y + sym(et + L * x) for (y, _), x in zip(readings, dx)]
    d = [
        sum((-1) ** (k - j) * comb(k, j) * uobs[j] for j in range(k + 1))
        for k in range(1, 4)
    ]
    assert d[0] > 0
    return d[0], [d[1] / d[0], d[2] / d[0]], sign, uobs


def series(q, u, grad=False):
    c = [evaluate(p, u) for p in COEF[1:]]
    if grad:
        cu = [evaluate(p, u) for p in DCOEF[1:]]
    vals = []
    du = []
    dq = []
    for coef in MOM:
        p = [a * v for a, v in zip(c, coef)]
        vals.append(evaluate(p, q))
        if grad:
            du.append(evaluate([a * v for a, v in zip(cu, coef)], q))
            dq.append(evaluate(derivative(p), q))
    return (vals, dq, du) if grad else vals


def tail(q, j):
    # For complex |y|=0.4, |2y-(1-u)y^2|<=0.96 in 0<=u<=1. The
    # exact series in that argument has |W|<=1. Bound every omitted
    # Taylor coefficient with Cauchy's estimate before differencing.
    ratio = j * q.upper() / A(".4")
    assert ratio < 1
    return (ratio ** (ORDER + 1) / (1 - ratio)).upper()


def spectral_coefficients(times, q, u, radius):
    """Recover g directly from the first two coefficients of delay in step number."""
    # At j=0,1,2,3 these cubic interpolation weights give [j] and [j²].
    # Correct their contamination from all terms j^4 and higher before
    # dividing. Exact c1=Rq, c2=Ru q²/8 imply 4 c2/c1² = M/R².
    weights = [
        [A(-11) / 6, A(3), -A(3) / 2, A(1) / 3],
        [A(1), -A(5) / 2, A(2), -A(1) / 2],
    ]
    coefficients = [radius * q**n * evaluate(COEF[n], u) for n in range(4, ORDER + 1)]
    corrected = []
    for row in weights:
        value = sum(a * t for a, t in zip(row, times))
        for n, c in enumerate(coefficients, 4):
            value -= c * sum(a * j**n for j, a in enumerate(row))
        remainder = radius.upper() * sum(
            abs(a) * tail(q, j) for j, a in enumerate(row) if j
        )
        corrected.append(value + sym(remainder))
    c1, c2 = corrected
    assert c1 > 0
    return c1, c2


def solve(raw, step, et, ej, maxdepth, include_slope=False):
    Rmin, Rmax = A(".7"), A("1.1")
    Alo, Ahi = A(".05"), A(".25")
    kmin, kmax = A(".25"), A(".85")
    d1, rat, sign, times = rat_bounds(raw, step, et, ej, Rmax, Alo)
    start = [(step / Ahi).union(step / Alo), kmin.union(kmax)]
    identity = Mat([[1, 0], [0, 1]])
    remaining = [(start, 0)]
    accepted = []
    count = 0

    def expressions(vals):
        return [vals[k + 1] - rat[k] * vals[0] for k in range(2)]

    while remaining:
        box, depth = remaining.pop()
        count += 1
        assert count < 200000
        wiped = False
        for _ in range(6):
            q, u = box
            v, dq, du = series(q, u, True)
            rem = [
                (2 ** (k + 2) * tail(q, k + 2) + abs(rat[k]) * tail(q, 1)) / q.lower()
                for k in range(2)
            ]
            g = expressions(v)
            if any(not (x + sym(r)).contains(0) for x, r in zip(g, rem)):
                wiped = True
                break
            jq, ju = expressions(dq), expressions(du)
            J = Mat([[a, b] for a, b in zip(jq, ju)])
            try:
                C = Mat([[J[i, j].mid() for j in range(2)] for i in range(2)]).inv()
            except ZeroDivisionError:
                break
            mid = [w.mid() for w in box]
            f = expressions(series(*mid))
            # Any actual zero of the full ratios satisfies the polynomial
            # system with some constant residual in the following boxes.
            f0 = Mat([[z + sym(r)] for z, r in zip(f, rem)])
            corr = Mat([[z - y] for z, y in zip(box, mid)])
            K = Mat([[v] for v in mid]) - C * f0 + (identity - C * J) * corr
            if any(not box[i].overlaps(K[i, 0]) for i in range(2)):
                wiped = True
                break
            new = [box[i].intersection(K[i, 0]) for i in range(2)]
            gain = max(float(new[i].rad() / box[i].rad()) for i in range(2))
            box = new
            if gain > 0.85:
                break
        if wiped:
            continue
        if depth >= maxdepth or (box[0].rad() < A("2e-7") and box[1].rad() < A("2e-5")):
            accepted.append(box)
            continue
        k = 0 if float(box[0].rad()) / 0.04 > float(box[1].rad()) / 0.6 else 1
        mid = box[k].mid()
        for side in [box[k].lower().union(mid), mid.union(box[k].upper())]:
            new = box.copy()
            new[k] = side
            remaining.append((new, depth + 1))
    if not accepted:
        raise ValueError("no physical box survives")
    hull = None
    for q, u in accepted:
        w = q * series(q, u)[0] + sym(tail(q, 1))
        assert w > 0
        R = d1 / w
        if not R.overlaps(Rmin.union(Rmax)):
            continue
        R = R.intersection(Rmin.union(Rmax))
        M = u * R / 2
        g = u / (2 * R)
        c1, c2 = spectral_coefficients(times, q, u, R)
        centered = 4 * c2 / c1**2
        if not g.overlaps(centered):
            continue
        v = [R, M, g, g.intersection(centered)]
        if include_slope:
            v.append(sign * step / c1)
        hull = v if hull is None else [a.union(b) for a, b in zip(hull, v)]
    assert hull is not None and all(w.is_finite() for w in hull)
    return sign, count, len(accepted), hull


def validate(raw, precision):
    step = A(raw["step_J"])
    et, ej, depth = precision
    print("errors in arrival time and reciprocal frequency", et, ej)
    results = []
    for k, packet in enumerate(raw["packets"]):
        assert len(packet) == 4
        measured = [(A(t) / raw["unit"], A(j) / raw["unit"]) for t, j in packet]
        sign, count, kept, hull = solve(measured, step, A(et), A(ej), depth)
        print(
            "packet",
            k,
            "direction",
            sign,
            "processed boxes",
            count,
            "retained boxes",
            kept,
        )
        for name, v in zip(
            (
                "radius",
                "exterior mass",
                "M/R^2 from geometry",
                "M/R^2 from spectral coefficients",
            ),
            hull,
        ):
            print(name, "between", v.lower().str(13), v.upper().str(13))
        results.append((k, sign, hull))
    pairs = [
        (i, j)
        for i, s, a in results
        for j, t, b in results
        if s < 0 < t and a[2].overlaps(b[2])
    ]
    print("opposite-leg acceleration intervals that overlap", pairs)
    centered = [
        (i, j)
        for i, s, a in results
        for j, t, b in results
        if s < 0 < t and a[3].overlaps(b[3])
    ]
    print("opposite-leg centered acceleration intervals that overlap", centered)
    return pairs, centered, results


def factored_delay_series():
    """Tables for ΔW/q, Δ²W/(u q²), Δ³W/(u q³), regular at u=q=0."""
    # For complex compactness at distance <=1/8 from [0,1], |1-u*x|
    # and |1-u| are <=9/8. The convergent geodesic series then gives
    # |W|<1 for |y|<=.34, since (2*.34+(9/8)*.34²)*(9/8)<1.
    radius = A(".34")
    expansion = A(9) / 8
    assert (2 * radius + expansion * radius**2) * expansion < 1
    tables = []
    for k in (1, 2, 3):
        rows = []
        for n in range(k, ORDER + 1):
            polynomial = COEF[n]
            if k > 1:
                # W(y;0)=y exactly. All n>=2 powers contain u.
                assert polynomial[0] == 0
                polynomial = polynomial[1:]
            moment = MOM[k - 1][n - 1]
            # The kth difference of j^n counts onto maps to k labels.
            assert 0 < moment <= k**n
            rows.append([moment * c for c in polynomial])
        # The absolute Taylor coefficient is bounded by radius^-n and
        # its compactness derivative by 8*radius^-n. For n>=2,
        # c_n(u)/u = integral_0^1 c_n'(tu)dt, with derivative bounded
        # by 64*radius^-n (the integral of t cancels the factor 2!).
        value_bound, u_bound = (1, 8) if k == 1 else (8, 64)
        z = k * A(".05") / radius
        start = ORDER + 1 - k
        scale = (k / radius) ** k
        tail = scale * z**start / (1 - z)
        qtail = (
            scale
            * (k / radius)
            * z ** (start - 1)
            * (start / (1 - z) + z / (1 - z) ** 2)
        )
        tables.append(
            (
                rows,
                [derivative(r) for r in rows],
                sym(value_bound * tail),
                sym(value_bound * qtail),
                sym(u_bound * tail),
            )
        )
    return tables


def verify_four_crossings():
    """Rank, scale monotonicity and global uniqueness for all exterior radii at small steps."""
    tables = factored_delay_series()
    floors = None
    for i in range(16):
        q = (A(i) / 320).union(A(i + 1) / 320)
        for j in range(16):
            u = (A(j) / 16).union(A(j + 1) / 16)
            values = []
            for rows, derivatives, t0, tq, tu in tables:
                coeffs = [evaluate(r, u) for r in rows]
                values.append(
                    (
                        evaluate(coeffs, q) + t0,
                        evaluate(derivative(coeffs), q) + tq,
                        evaluate([evaluate(r, u) for r in derivatives], q) + tu,
                    )
                )
            a, aq, au = values[0]
            assert a > 0

            def normalized(row):
                v, dq, du = row
                b = v / a
                return b, (dq - b * aq) / a, (du - b * au) / a

            b, bq, bu = normalized(values[1])
            c, cq, cu = normalized(values[2])
            # phi=u*q*b, psi=u*q^2*c. Check residual factors including
            # the limiting faces u=0,q=0; physical identifiability
            # itself requires u,q strictly positive.
            first_u = b + u * bu
            first_q = b + q * bq
            second_u = c + u * cu
            second_q = 2 * c + q * cq
            determinant = first_u * second_q - first_q * second_u
            scale_change = (a + q * aq) * first_u - u * au * first_q
            tests = [first_u, first_q, determinant, scale_change]
            assert all(v > 0 for v in tests)
            bounds = [v.lower() for v in tests]
            floors = [min(x, y) for x, y in zip(floors, bounds)] if floors else bounds
    print(
        "four-crossing rectangle: 256 closed cells through the limiting faces; 0<u<1 and 0<q<=.05"
    )
    print("lower bounds for phi_u/q, phi_q/u, determinant/(u*q^2), scale minor/q")
    print(*[x.str(11) for x in floors])
    print(
        "PASS global four-crossing identifiability and interior three-crossing ambiguity."
    )


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("raw", type=Path)
    opt = cli.parse_args()
    data = json.loads(opt.raw.read_text())
    assert (
        isinstance(data["unit"], int) and data["unit"] > 0 and len(data["packets"]) == 6
    )
    verify_four_crossings()
    fine, cf, states = validate(data, ("1e-10", "1e-12", 10))
    middle, cm, _ = validate(data, ("1e-8", "1e-10", 12))
    loose, cl, _ = validate(data, ("1e-7", "1e-9", 10))
    # Report consequences of the data-only calculation. These expectations
    # validate this particular synthetic record and do not restrict the solve.
    assert len(fine) == len(middle) == 3 and sorted(t for p in fine for t in p) == list(
        range(6)
    )
    assert cf == cm == cl == fine
    assert fine == middle and len(loose) == 5 and set(middle) <= set(loose)
    assert all((a[0].upper() - a[0].lower()) < A(".00166") for i, s, a in states)
    assert all((a[1].upper() - a[1].lower()) < A(".00096") for i, s, a in states)
    print(
        "PASS unique conditional pair assignment at all three precisions with the centered test; the geometry-only bound leaves five candidate links at the coarsest."
    )


if __name__ == "__main__":
    main()
