"""Offline replication of the checks in Appendix C.

Run Python 3.10+ with NumPy and SciPy.  A failure raises an exception.
All money values are in the common per-bit units of the manuscript.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product, permutations
from math import ceil, cos, log2, pi, sin, sqrt
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linear_sum_assignment, linprog
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import minimum_spanning_tree


SEED, TOL = 20261220, 1.0e-7
checks, errors = Counter(), defaultdict(float)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def match(key, a, b):
    diff = float(abs(a-b))
    require(diff <= TOL, (key, a, b))
    checks[key] += 1
    errors[key] = max(errors[key], diff)


def solve(c, **kw):
    result = linprog(c, method="highs", **kw)
    require(result.success, result.message)
    return result


def members(mask):
    return [i for i in range(mask.bit_length()) if (mask >> i) & 1]


@lru_cache(None)
def incidence(k):
    return np.array([[int(mask >> i & 1) for i in range(k)]
                     for mask in range(1, (1 << k)-1)], dtype=float)


@lru_cache(None)
def partitions(mask):
    """Enumerate each UNORDERED set partition once by anchoring its first part."""
    if not mask:
        return ((),)
    out = []
    sub = mask
    while sub:
        if sub & (mask & -mask):
            for part in partitions(mask ^ sub):
                out.append((sub,) + part)
        sub = (sub-1) & mask
    return tuple(out)


def partition_statistics(bills, e=0.0, tau=0.0):
    """Includes the grand partition for R. Least cores are clipped at zero."""
    grand = len(bills)-1
    recovery = split = float("inf")
    least = strict = 0.0
    impossible = False
    for part in partitions(grand):
        active = sum(s.bit_count() >= 2 for s in part)
        total = sum(bills[s] for s in part)
        recovery = min(recovery, total + active*e + (len(part)-active)*tau)
        if len(part) > 1:
            gap = bills[grand] - total
            split = min(split, total)
            least = max(least, gap/len(part))
            if active:
                strict = max(strict, gap/active)
            elif gap > TOL:
                impossible = True
    return recovery, least, (None if impossible else strict), split


def cut_value(d):
    """One row per nonempty cut oriented away from the last vertex."""
    k = len(d)
    edges = list(combinations(range(k), 2))
    prices = [d[i, j] for i, j in edges]
    rows = np.array([[-(((s >> i) ^ (s >> j)) & 1) for i, j in edges]
                     for s in range(1, 1 << (k-1))])
    return solve(prices, A_ub=rows, b_ub=-np.ones(len(rows))).fun


def half_tour(d):
    return sum(d[i, (i+1) % len(d)] for i in range(len(d)))/2


def costs(points, values, F=0., lam=1., h=0., by_cut=False):
    d = cdist(points, points)
    out = [0.]
    for mask in range(1, 1 << len(d)):
        idx = members(mask)
        a = d[np.ix_(idx, idx)]
        if len(idx) == 1:
            out.append(values[idx[0]])
        else:
            base = cut_value(a) if by_cut else half_tour(a)
            out.append(F + lam*base + h*a.sum()/2)
    return d, np.array(out, dtype=float)


def limits(bills, e=0., tau=0., pairs_only=False):
    k = (len(bills)-1).bit_length()
    A = incidence(k)
    size = A.sum(axis=1)
    keep = size <= (2 if pairs_only else k-1)
    bounds = bills[1:-1]+np.where(size == 1, tau, e)
    return A[keep], bounds[keep]


def recovery_lp(bills, e=0., tau=0., pairs_only=False, signed=True):
    """Only proper, nonempty coalitions. Its objective may exceed the bill."""
    A, b = limits(bills, e, tau, pairs_only)
    return -solve(-np.ones(A.shape[1]), A_ub=A, b_ub=b,
                  bounds=(None if signed else 0., None)).fun


def least_lp(bills, strict=False, pairs_only=False):
    A, b = limits(bills, pairs_only=pairs_only)
    k = A.shape[1]
    w = (A.sum(axis=1) > 1).astype(float) if strict else np.ones(len(b))
    ans = linprog([0.]*k+[1.], A_ub=np.column_stack([A, -w]), b_ub=b,
                  A_eq=[[1.]*k+[0.]], b_eq=[bills[-1]],
                  bounds=[(None, None)]*k+[(0., None)], method="highs")
    if strict and ans.status == 2:
        return None
    require(ans.success, ans.message)
    return ans.fun


def assignment(d, values, lam, back, tau=0.):
    n = len(d)
    cost = lam*d/2 + back*np.tril(np.ones_like(d), -1)
    np.fill_diagonal(cost, np.array(values)+tau)
    row, col = linear_sum_assignment(cost)
    total = cost[row, col].sum()
    all_rows = np.eye(n)
    A = np.column_stack([np.repeat(all_rows, n, axis=0),
                         np.tile(all_rows, (n, 1))])
    dual = solve(-np.ones(2*n), A_ub=A, b_ub=cost.ravel(),
                 bounds=(None, None))
    match("assignment_vs_dual", total, -dual.fun)
    return total, dual.x[:n]+dual.x[n:]


def nonnegative(x, d, lam, back):
    y = x.copy()
    for i in range(len(y)):
        if y[i] < 0.:
            y[i] = 0.
            # Up to numerical error only one other entry can be affected.
            y = np.minimum(y, back+lam*d[i])
    return y


def verify_case(points, v, F, lam, e, tau, by_cut=False):
    k = len(v)
    d, bills = costs(points, v, F, lam, by_cut=by_cut)
    R, least, strict, _ = partition_statistics(bills, e, tau)
    opt, x = assignment(d, v, lam, F+e, tau)
    match("partition_vs_assignment", R, opt)
    subsidy = max(0., bills[-1]-R)
    for signed in [True, False]:
        Rp = recovery_lp(bills, e, tau, signed=signed)
        key = "signed_subsidy" if signed else "nonnegative_subsidy"
        match(key, subsidy, max(0., bills[-1]-Rp))
    corrected = nonnegative(x, d, lam, F+e)
    A, b = limits(bills, e, tau)
    match("charge_total", corrected.sum(), R)
    match("charge_violation", max(0., float(max(A @ corrected - b))), 0.)
    require(min(corrected) >= -TOL, "negative charge")
    if by_cut:
        match("cut_vs_pair_constraints", R, recovery_lp(bills, pairs_only=True))
        return
    match("uniform_least_core", least, least_lp(bills))
    actual_strict = least_lp(bills, strict=True)
    if strict is None:
        require(actual_strict is None, "strict IR should fail")
        checks["strict_ir_infeasible"] += 1
    else:
        match("strict_ir_feasible", strict, actual_strict)


def random_checks():
    rng = np.random.default_rng(SEED)
    count = Counter()
    for k in range(3, 9):
        for j in range(12):
            angles = np.sort(rng.uniform(0, 2*pi, k))
            pts = np.column_stack((3*np.cos(angles), np.sin(angles)))
            if j == 0:
                pts[:, 0], pts[:, 1] = np.arange(k), 0.
            lam = 0. if j == 1 else float(rng.uniform(.05, 2))
            v = rng.uniform(0, 4., k) if j % 4 else np.full(k, 12.)
            F, e, tau = rng.uniform(0, 2, 3)
            if j in [0, 4, 8]:
                F, e, tau = 0., 0., 0.
            if j % 4 == 2:
                v[j % k] = 0.
            verify_case(pts, v, F, lam, e, tau)
            count["boundary"] += 1
    for k in range(4, 8):
        for j in range(4):
            # First three vertices fix a nondegenerate hull.
            corners = np.array([[0., 0.], [4., 0.], [1., 3.]])
            inner = rng.dirichlet(np.ones(3), k-3) @ corners
            pts = np.vstack([corners, inner])
            v = rng.uniform(0, 4., k) if j % 2 else np.full(k, 8.)
            verify_case(pts, v, 0., float(rng.uniform(.05, 2.)), 0., 0., True)
            count["interior"] += 1
    return dict(count)


def examples():
    out = {}
    rect = [[0, 0], [4, 0], [4, 1], [0, 1]]
    vals = [2.5]*4
    rows = []
    for F in range(9):
        d, c = costs(rect, vals, F)
        gap = max(0., c[-1]-recovery_lp(c))
        match("rectangle", gap, max(0., 3.-F, F-5.))
        rows.append({"F": F, "subsidy": gap})
    out["rectangle"] = rows
    five = [[0, 0], [0, 2], [6, 2], [7, 1], [6, 0]]
    for F in [0., 3.]:
        d, c = costs(five, [20.]*5, F)
        full = max(0., c[-1]-recovery_lp(c))
        pair = max(0., c[-1]-recovery_lp(c, pairs_only=True))
        least = least_lp(c)
        p_least = least_lp(c, pairs_only=True)
        match("five_full_subsidy", full, 4.-F)
        match("five_pair_subsidy", pair, max(0., 4.-1.5*F))
        match("five_full_least", least, (4.-F)/2)
        match("five_pair_least", p_least, max(0., (4.-1.5*F)/2.5))
        out[f"five_F{F:g}"] = dict(bill=c[-1], subsidy=full,
                                    pair_subsidy=pair, least=least, pair_least=p_least)
    center = [[0., 0.], [1., 0.], [.5, sqrt(3.)/2], [.5, sqrt(3.)/6]]
    _, c = costs(center, [10.]*4, by_cut=True)
    match("center", c[-1], 1.+1./sqrt(3.))
    out["triangle_with_center"] = dict(bill=c[-1], hull=1.5,
                                        subsidy=c[-1]-recovery_lp(c))
    six = [[0., 1.], [3., .9], [3., -.9], [0., -1.], [-3., -.9], [-3., .9]]
    _, c = costs(six, [10.]*6)
    gap = c[-1]-recovery_lp(c)
    require(gap > 0., "hexagon should require support")
    out["hexagon"] = dict(bill=c[-1], subsidy=gap,
                          chord_violation=2*sqrt(9.01)-3.8)
    h, phi = 1./40., (1.+sqrt(5.))/2.
    pent = [[cos(2.*j*pi/5)/(2*sin(pi/5)), sin(2.*j*pi/5)/(2*sin(pi/5))]
            for j in range(5)]
    d, c = costs(pent, [10.]*5, h=h)
    r = recovery_lp(c)
    split = partition_statistics(c)[3]
    match("pentagon_bill", c[-1], 2.5+5*h*(1+phi))
    match("pentagon_split", split, 2+phi/2+h*(3+phi))
    match("pentagon_recovery", r, 2.5*(1+h))
    require(r < c[-1] < split, "pentagon ordering")
    out["pentagon"] = dict(bill=c[-1], recovery=r, subsidy=c[-1]-r,
                           cheapest_proper_partition=split,
                           net_partition_advantage=split-c[-1])
    return out


def small_interior():
    """Exercise the small-site theorem for positive setup fees and slacks."""
    rng = np.random.default_rng(SEED+1)
    counts = Counter()
    for k in (4, 5):
        corners = np.array([[0., 0.], [4., 0.], [1., 3.]])
        for j in range(16):
            inner = rng.dirichlet(np.ones(3), k-3) @ corners
            pts = np.vstack([corners, inner])
            F, lam, e, tau = rng.uniform(.05, 2., 4)
            if j % 3 == 0:
                e, tau = 0., 0.
            vals = rng.uniform(0., 3., k) if j % 2 else np.full(k, 9.)
            d, c = costs(pts, vals, F, lam, by_cut=True)
            R, least, strict, _ = partition_statistics(c, e, tau)
            gap = max(0., c[-1]-R)
            for signed in (True, False):
                actual = max(0., c[-1]-recovery_lp(c, e, tau, signed=signed))
                match("small_interior_subsidy", actual, gap)
            match("small_interior_least", least, least_lp(c))
            strict_lp = least_lp(c, strict=True)
            if strict is None:
                require(strict_lp is None, "small interior strict infeasible")
            else:
                match("small_interior_strict", strict, strict_lp)
            for s in range(1, len(c)):
                if s.bit_count() >= 2:
                    sub = members(s)
                    for i in sub:
                        if len(sub) >= 3:
                            require(c[s ^ (1 << i)] <= c[s]+TOL, "loss of monotonicity")
                    if len(sub) <= 4:
                        half = min(half_tour(d[np.ix_(idx, idx)]) for idx in permutations(sub))
                        match("small_interior_half_tour", c[s], F+lam*half)
            counts["positive_subsidy" if gap > TOL else "no_subsidy"] += 1
    return dict(counts)


def regular_polygons():
    """Directly test the parity distinction and the odd threshold at p = 1."""
    rows = []
    for k in range(4, 11):
        pts = [[cos(2.*j*pi/k)/(2*sin(pi/k)), sin(2.*j*pi/k)/(2*sin(pi/k))]
               for j in range(k)]
        u = 2*cos(pi/k)
        g = (u-1.)/2.
        dk = k/(4*sin(pi/(2*k))**2)
        lam = .75
        crit = lam*g/(dk-k/2.-u-.5) if k % 2 else None
        tests = [crit/2., crit, 2.*crit] if k % 2 else [.01, .1]
        vals = [1.e4]*k
        for h in tests:
            d, c = costs(pts, vals, lam=lam, h=h)
            match("polygon_distances", d.sum()/2., dk)
            split = partition_statistics(c)[3]
            recovered = recovery_lp(c)
            target = (lam+h)*k/2.
            expected = target+lam*g+h*(u+.5) if k % 2 else target
            match("polygon_recovery", recovered, target)
            match("polygon_split", split, expected)
            match("polygon_subsidy", c[-1]-recovered, h*(dk-k/2.))
            if k % 2:
                if h < crit:
                    require(split > c[-1], "below odd threshold")
                elif h == crit:
                    match("polygon_threshold", split, c[-1])
                else:
                    require(split < c[-1], "above odd threshold")
            rows.append(dict(k=k, lam=lam, h=h, h_critical_odd=crit,
                             bill=c[-1], best_split=split, recovery=recovered))
    return rows


def finite_band(n, eps=1e-4, b=5, q=10000):
    """A conservative bound, with one summand and price one."""
    p = np.array([[0., 0.], [4., 0.], [4., 1.], [0., 1.]])
    d, c = costs(p, [2.5]*4)
    lower, upper = c.copy(), c.copy()
    alpha, beta = log2(1.+3.*eps), b/(b+q)
    theta = 1.-alpha-beta
    require(theta > 0., "invalid parameters")
    entropy = -sum(x*log2(x) for x in [theta, alpha, beta] if x > 0.)
    for mask in range(1, len(c)):
        ids = members(mask)
        s = len(ids)
        if s == 1:
            continue
        pts = p[ids]
        # This choice supplies an upper bound on chi, hence a lower bill.
        chi_upper = max(0., np.linalg.norm(pts-pts.mean(axis=0), axis=1).sum()-c[mask])
        lower[mask] = max(0., c[mask] -
                          ((alpha+beta)*chi_upper+c[mask]*entropy/n)/theta)
        if s == 2:
            continue
        t = ceil(sqrt(n/2))+2
        width = t*t+t*log2(s-1)+log2(s)
        mst = minimum_spanning_tree(d[np.ix_(ids, ids)]).sum()
        upper[mask] = min(mst, 2*c[mask]*width/n)
    require(np.all(lower <= upper+1e-12), "inverted bill interval")
    lo = max(0., lower[-1]-recovery_lp(upper))
    hi = max(0., upper[-1]-recovery_lp(lower))
    require(lo <= 3.+TOL and hi >= 3.-TOL, "rectangle control")
    return dict(n=n, b=b, q=q, eps=eps, bill_low=lower[-1], bill_high=upper[-1],
                subsidy_low=lo, subsidy_high=hi)


def finite_ring(s, t=2, M=3):
    """Enumerate all locally legal cycles for a small instance of Appendix A.

    The small parameters test exact extraction, not the asymptotic sizing rule.
    Enumerate all chains through the nonzero local maps and test closure.
    """
    B, L = (s-1)*M, ((s-1)*M)**t
    layers = defaultdict(list)
    for digits in product(range(M), repeat=t):
        a = sum(v*(B**j) for j, v in enumerate(digits))
        layers[sum(v*v for v in digits)].append(a)
    sphere = max(layers.values(), key=len)
    full = list(product(range(L), sphere))
    selected = full[:1 << (len(full).bit_length()-1)]
    forward = [defaultdict(list) for _ in range(s-1)]
    closing = {}
    for idx, (u, a) in enumerate(selected):
        wires = [u+j*a for j in range(s)]
        require(max(wires) < s*L, "edge capacity")
        for j in range(s-1):
            forward[j][wires[j]].append((wires[j+1], idx))
        closing[(wires[-1], wires[0])] = idx

    result = Counter()

    def extend(j, last, start, labels):
        if j == s-1:
            key = (last, start)
            if key in closing:
                result[labels+(closing[key],)] += 1
            return
        for nxt, tag in forward[j][last]:
            extend(j+1, nxt, start, labels+(tag,))

    for z0 in range(s*L):
        extend(0, z0, z0, ())
    require(result == Counter({(i,)*s: 1 for i in range(len(selected))}),
            "unexpected tensor coefficient")
    return dict(s=s, t=t, M=M, layer=sphere, edge_dimension=s*L,
                diagonal_entries=len(selected), off_diagonal_entries=0)


if __name__ == "__main__":
    summary = dict(seed=SEED, absolute_tolerance=TOL,
                   samples=random_checks(), examples=examples(),
                   polygon_tests=regular_polygons(), small_interior=small_interior(),
                   finite_bands=[finite_band(n) for n in (2**12, 2**16, 2**20)],
                   ring_checks=[finite_ring(s) for s in (3, 4, 5, 6)],
                   checks=dict(checks), max_abs_diff=dict(errors))
    # Round only for portable presentation. Tests above use full precision.
    def rounded(x):
        if isinstance(x, (float, np.floating)):
            return float(format(float(x), ".13g"))
        if isinstance(x, dict):
            return {k: rounded(v) for k, v in x.items()}
        if isinstance(x, list):
            return [rounded(v) for v in x]
        return x
    dest = Path(__file__).with_name("results.json")
    dest.write_text(json.dumps(rounded(summary), indent=2, sort_keys=True,
                               allow_nan=False)+"\n", encoding="utf-8")
    print("PASS", dict(summary["samples"]), "max. numerical discrepancy", max(errors.values()))
    print("Wrote", dest.name)

