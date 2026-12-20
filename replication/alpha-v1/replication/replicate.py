"""Replicate the paper's finite checks and synthetic experiments.

Python >=3.10, NumPy >=1.24.  No internet, trading APIs, or private files.
Running this script writes only JSON and CSV to a dedicated result directory.
All logarithms in the technical cost formulas are binary.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import json
import math
from pathlib import Path

import numpy as np


RT2 = math.sqrt(2)
DELTA = 2.0
TOL = 1e-10


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def near(x, y, message, tol=TOL):
    require(abs(x-y) <= tol*max(1.0, abs(x), abs(y)), f"{message} ({x}, {y})")


def dump_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def q0(d):
    return d**(-RT2)


def total_width(d):
    return 2*RT2*math.log2(d)


def projected_bound(d, widths):
    return min(1.0, sum(2**(b/DELTA) for b in widths)*q0(d))


def deterministic_bounds(d, u, f, tau):
    """Equation (8) plus a single-term construction.  0 <= u <= 1."""
    if not 0 <= u <= 1:
        raise ValueError("u must be on [0, 1]")
    if not u:
        return 0.0, 0.0, 0, 0
    k = math.ceil(u*d*d)
    h, l = min(((h, (k+h-1)//h) for h in range(1, d+1) if h*d >= k),
               key=lambda v: (v[0]*v[1], abs(v[0]-v[1])))
    lower = f + tau*max(0, total_width(d)+DELTA*math.log2(u))
    upper = f + RT2*tau*math.log2(h*l)
    return lower, upper, h, l


def price_power(k, q):
    if not q:
        return 0.0
    return q/(k+(1-k)*q)**2


def cost_grid():
    rows = []
    d, f, F, xi = 16, 0.30, 0.60, 0.20
    tau = (F-f)/total_width(d)
    require(f/F > q0(d)**xi, "Strong fee condition is required")
    for j in range(257):
        u = j/256
        lo, hi, h, l = deterministic_bounds(d, u, f, tau)
        require(F*u <= lo+TOL <= hi+2*TOL <= F+3*TOL, "Ordering of cost bounds")
        require(h*l/d**2 >= u, "Attainable construction")
        require(lo/F+TOL >= u**xi >= price_power((1+xi)/2, u)-TOL, "Power inequality")
        rows.append(dict(required_quality=u, random_cost=F*u, lower_cost=lo,
                         upper_cost=hi, retained_ac=h, retained_bd=l))
    return rows


def trade_values(n, s, r, lam):
    a = r+2*lam
    if n == 0:
        return 0.0, None, s**2/(2*a)
    y = s/(r+(n+1)*lam)
    G = a*y*y/2
    D = (s-lam*n*y)**2/(2*a)
    near(D, ((r+lam)/a)**2*G, "Outsider deviation")
    near(G, y*(s-lam*n*y)-r*y*y/2, "Participant value")
    return y, G, D


def pure_equilibria(fees, s, r, lam):
    """Enumerate all subsets without using any sorting convention."""
    candidates = []
    for n in range(len(fees)+1):
        _, G, D = trade_values(n, s, r, lam)
        for members in itertools.combinations(range(len(fees)), n):
            if all((fees[i] <= G+TOL if i in members else fees[i] >= D-TOL)
                   for i in range(len(fees))):
                candidates.append(members)
    return candidates


def fixed_scenarios(s, r, lam, M):
    out = []
    for case, fees in [
        ("baseline", [0.6]*M), ("first_adopter", [0.33]+[0.6]*(M-1)),
        ("industry", [0.33]*M),
    ]:
        sets = pure_equilibria(fees, s, r, lam)
        sizes = {len(x) for x in sets}
        require(len(sizes) == 1, "Unique count in illustration")
        n = sizes.pop()
        y, G, D = trade_values(n, s, r, lam)
        out.append(dict(scenario=case, firms=M, pure_active=n, pure_subsets=len(sets),
                        contains_first=sum(0 in x for x in sets),
                        first_fee=fees[0], other_fee=fees[1], size=y,
                        participant_gross=G, outsider_gross=D, total_gross=n*G,
                        first_net_if_active=G-fees[0],
                        first_net_if_inactive=0.0,
                        guaranteed_first_active=all(0 in x for x in sets)))
    return out


def bisect(fun, lo, hi):
    flo, fhi = fun(lo), fun(hi)
    if flo == 0:
        return lo
    if fhi == 0:
        return hi
    require(flo < 0 < fhi, "Root not bracketed")
    for _ in range(85):
        mid = (lo+hi)/2
        if fun(mid) > 0:
            hi = mid
        else:
            lo = mid
    return (hi+lo)/2


def endogenous(M, prob, s, r, sigma):
    """Equation (26), including pure n by setting M=n and prob=1."""
    def scale(lam):
        return s/(r+lam*(2+(M-1)*prob))
    lam = bisect(lambda t: t*sigma**2-M*prob*(r+t)*scale(t)**2,
                 0.0, 1.0+s/(2*sigma))
    y = scale(lam)
    a = r+2*lam
    gross = a*y*y/2
    mean = M*prob
    second = mean*(1+(M-1)*prob)
    yvar = second*y*y+sigma*sigma
    explained = (mean*y)**2/yvar
    near(lam, s*mean*y/yvar, "Quote is a linear projection")
    near(explained, lam*mean*y/s, "Price informativeness")
    near(gross, y*(s-lam*(1+(M-1)*prob)*y)-r*y*y/2, "Conditional gross")
    return dict(M=M, prob=prob, mean_active=mean, impact=lam,
                size=y, conditional_gross=gross, explained=explained)


def endogenous_mix(M, F, s, r, sigma):
    g = lambda prob: endogenous(M, prob, s, r, sigma)["conditional_gross"]
    prob = (0.0 if F >= g(0.0) else (1.0 if F <= g(1.0)
                                    else bisect(lambda p: F-g(p), 0.0, 1.0)))
    return dict(fee=F, **endogenous(M, prob, s, r, sigma))


def depth_checks(s, r, sigma, M):
    allp = [endogenous(M, j/100, s, r, sigma) for j in range(101)]
    for x, y in zip(allp, allp[1:]):
        require(x["conditional_gross"] > y["conditional_gross"], "Symmetric gross decreases")
        require(x["explained"] < y["explained"], "Informativeness increases")
    pure = [endogenous(n, 1.0, s, r, sigma) for n in range(1, 65)]
    for n, x in enumerate(pure, 1):
        omega = x["impact"]/(r+x["impact"])
        t = n*omega
        near(n, t+(r*sigma/s)*math.sqrt(t)*(1+t), "Change of variables")
        if n > 1:
            require(x["conditional_gross"] < pure[n-2]["conditional_gross"], "Pure gross decreases")
    require(pure[0]["conditional_gross"] < 3 < s*s/(2*r), "No pure equilibrium for F=3")
    mixed = [endogenous_mix(M, F, s, r, sigma) for F in (3.0, 1.5)]
    for x in mixed:
        near(x["conditional_gross"], x["fee"], "Indifference")
        require(0 < x["prob"] < 1, "Interior equilibrium")
    return allp, pure, mixed


def diffusion(plug, post, hazard, discount):
    exact = post/(1-discount)+(plug-post)/(1-discount*(1-hazard))
    grid = sum(discount**t*(post+(plug-post)*(1-hazard)**t) for t in range(1200))
    near(exact, grid, "Discounted value by geometric summation")
    return dict(leader_net=plug, post_net=post, hazard=hazard, discount=discount,
                expected_lead=1/hazard, discounted=exact)


# Pair order AB BC CD DA AC BD.  The cut capacity includes local output legs,
# which is important when a single shared alphabet exceeds the local dimension.
EDGES = ((0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3))
CUTS = tuple(range(16))


def rank_cut(dims, output_mask):
    value = 2**4
    for mask in CUTS:
        prod = 2**((mask ^ output_mask).bit_count())
        for (a, b), dim in zip(EDGES, dims):
            if ((mask >> a) ^ (mask >> b)) & 1:
                prod *= dim
        value = min(value, prod)
    return value


def binary_enumeration():
    """Finite, exhaustive d=2 checks, including every cheaper multi-term layout."""
    F, f, k = .64, .256, .6
    W = total_width(2)
    tau = (F-f)/W
    p = 2*tau
    half = f+tau*RT2
    shapes = []
    for dims in itertools.product(range(1, 8), range(1, 8), range(1, 8), range(1, 8),
                                  range(1, 4), range(1, 4)):
        width = sum((1 if j < 4 else RT2)*math.log2(v) for j, v in enumerate(dims))
        if width >= W-TOL:
            continue
        r1, r2 = (rank_cut(dims, mask) for mask in (0b0011, 0b1001))
        shapes.append((dims, width, min(r1, r2)))
        require(min(r1, r2) <= (1 if width < RT2-TOL else 2), "Single-term rank bound")
    candidates = [(f+tau*b, est, dims) for dims, b, est in shapes]
    short = [row for row in shapes if f+p+tau*row[1] < F-TOL]
    require(len(short) == 1 and short[0][1] == 0, "Only two empty layouts can be cheaper")
    require(f+2*p > F, "Three terms exceed the full price")
    candidates.append((f+p, 2, "two_empty"))
    candidates.append((F, 4, "full"))
    gross_bound = lambda R: sum([.25, .25, k*k/4, k*k/4][:R])
    best = max(gross_bound(R)-c for c, R, _ in candidates)
    near(best, .5-half, "No profitable deviation from partition")
    for j in range(1, 101):
        q = j/100
        fee = min(c for c, R, _ in candidates if R/4 >= q)
        near(fee, (f if q <= .25 else half if q <= .5 else F), "Exact three cost steps")
    require(q0(2) < f/F < q0(2)**.2, "Weak but not strong condition")
    require(k*k < F, "No third entrant")
    return dict(single_layouts_below_F=len(shapes), possible_pairs_below_F=len(short)**2,
                fee_table=[f, half, F], max_net_upper=best,
                split_net=.5-half, full_net_vs_half=(1+k*k)/2-F, sole_net=1-F,
                third_gross=k*k, weak=q0(2), strong=q0(2)**.2,
                ordinary_threshold=max(price_power(k, .25), 2*price_power(k, .50)-1))


LAYOUTS = np.array([[.75,.5,.75,.5,0,0], [.5,.75,.5,.75,0,0],
                    [1,.25,1,.25,0,0], [.25,1,.25,1,0,0]], dtype=float)
TARGET = np.array([0,0,0,0,1,1], dtype=float)


def flow_check():
    """Enumerate all 16 internal cut placements for a grid of 4 external imbalances."""
    # At a vertex, a left and a right port can be joined locally.  Removing the
    # common amount changes every min cut by this same additive constant.
    vals = np.arange(-8, 9, dtype=int)/8.0
    ports = np.array(list(itertools.product(vals, repeat=4)))
    flags = np.array([[(m >> v)&1 for v in range(4)] for m in CUTS])
    crosses = np.array([[row[a] ^ row[b] for a, b in EDGES] for row in flags])
    widths = np.vstack((TARGET, LAYOUTS))
    internal = widths @ crosses.T
    upper = []
    for subset in np.array_split(ports, 26):
        outer = np.maximum(subset, 0) @ (1-flags).T + np.maximum(-subset, 0) @ flags.T
        bounds = (outer[:, None, :] + internal[None, :, :]).min(axis=2)
        upper.append(bounds)
    bounds = np.concatenate(upper)
    require((bounds[:,1:].max(axis=1) >= bounds[:,0]-TOL).all(), "All min-cut capacity tests")
    # Each layout by itself fails some test, so switching layouts is essential.
    fail = (bounds[:,1:] < bounds[:,[0]]-TOL).sum(axis=0).tolist()
    require(min(fail) > 0, "Each individual layout has a failing cut")
    cases = []
    for N in (8, 16, 24, 32, 48, 64):
        single = 2**((2.5/RT2-2)*N)
        q_atg = projected_bound(2**N, [2.5*N]*4)
        cases.append(dict(N=N, joint_bound=q_atg, single_cut_bound=single,
                          full_width=2*RT2*N, four_term_width_with_fees=2.5*N+6,
                          max_kappa_for_ordinary_to_match=math.sqrt(q_atg/single)))
    return dict(port_cases=len(ports), failed_all=0, failed_by_layout=fail, examples=cases)


def qhat(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    return float(np.sum(x*y)**2/(np.sum(x*x)*np.sum(y*y)))


def sign_grid(n):
    return np.array(list(itertools.product((-1,1), repeat=n)), dtype=float)


def signals(z):
    d = z.shape[2]
    T = (z[:,0,:]*z[:,2,:]).sum(axis=1)*(z[:,1,:]*z[:,3,:]).sum(axis=1)/d
    R = z[:,:,0].prod(axis=1)
    return T, R


def exact_sign_checks(rng):
    """Evaluate all 256 local two-bit states before randomizing any coefficients."""
    z = sign_grid(8).reshape(-1,4,2)
    T, R = signals(z)
    Z = np.einsum("ia,ib,ic,id->iabcd", *[z[:,i,:] for i in range(4)]).reshape(len(z),16)
    near(float(np.linalg.norm(Z.T @ Z / len(z)-np.eye(16))), 0, "Gram equals identity")
    near(float(np.mean(T*T)), 1, "T normalization")
    near(qhat(T,R), .25, "Independent design")
    y1 = 2**20*z[:,0,0]*z[:,1,0]*z[:,2,1]*z[:,3,0]
    y2 = (-2**20*z[:,0,0]+z[:,0,1])*z[:,1,0]*z[:,2,1]*z[:,3,0]
    near(qhat(T,y1+y2), .25, "Cancellation example")
    kappa = float((np.linalg.norm(y1)+np.linalg.norm(y2))/np.linalg.norm(y1+y2))
    # Site functions are fully general tables in the two local signs, including
    # non-constant nonlinear entries.  Compare original and projected calculations.
    states = sign_grid(2)
    ix = np.array([sum((z[:,i,j]>0).astype(int)*2**(1-j) for j in range(2))
                   for i in range(4)])
    max_error = 0.0
    quality_max = 0.0
    for rep in range(120):
        # A binary AB wire, with arbitrary local tables at all four sites.
        a = [rng.normal(size=(4,2)) for _ in range(2)]
        b = [rng.normal(size=4) for _ in range(2)]
        raw = (a[0][ix[0]]*a[1][ix[1]]).sum(axis=1)*b[0][ix[2]]*b[1][ix[3]]
        local = [states.T @ x/4 for x in a+b]
        coeff = np.einsum("ax,bx,c,d->abcd", *local).reshape(-1)
        max_error = max(max_error, float(np.max(np.abs(Z.T @ raw/len(z)-coeff))))
        centered = raw-raw.mean()
        quality_max = max(quality_max, qhat(T, centered))
        require(qhat(T,centered) <= .25+TOL, "Binary one-edge ordinary upper bound")
    require(max_error < TOL, "Projection commutes with contraction")
    s = sign_grid(7)
    h = np.column_stack((s[:,4:7],s[:,4:7].prod(axis=1)))
    u = s[:,:4]
    z3 = np.stack((u,u*h), axis=2)
    for select in itertools.combinations(range(4), 3):
        _, counts = np.unique(z3[:,select,:].reshape(-1,6), axis=0, return_counts=True)
        require(len(counts)==64 and max(counts)==min(counts), "Three-wise independence")
    t3,r3 = signals(z3)
    near(qhat(t3,r3), .5, "Three-wise independence still fails")
    pair = sign_grid(8)
    za, zb = pair[:,4:6], pair[:,6:8]
    zp = np.stack([pair[:,i,None]*x for i,x in enumerate((za,zb,za,zb))], axis=1)
    flat = zp.reshape(-1,8)
    near(float(np.linalg.norm(flat.T@flat/len(flat)-np.eye(8))), 0, "Scalar covariance")
    tp,rp = signals(zp)
    near(qhat(tp,rp), 1.0, "Perfect cheap proxy")
    return dict(states=len(z), nonlinear_trials=120, projection_max_error=max_error,
                random_order_max_q=quality_max, cancellation_kappa=kappa,
                independent_q=qhat(T,R), threewise_q=qhat(t3,r3), pairwise_zero_cov_q=qhat(tp,rp))


def generalized_angle(q, delta):
    return ((math.sqrt(q)+delta)/(1+delta*math.sqrt(q)))**2


def gram_stress(rng):
    lo, hi = .49642004773269677, 2.4439140811455853
    delta = (hi-lo)/(hi+lo)
    bound = generalized_angle(q0(2), delta)
    largest_slack = 0.
    closest_slack = 1.
    for _ in range(250):
        # Common rotation is immaterial; draw x,y in the eigenbasis.
        root = np.sqrt(np.r_[lo, hi, rng.uniform(lo, hi, 14)])
        x,y = rng.normal(size=(2,16))
        trueq = qhat(x*root, y*root)
        gap = generalized_angle(qhat(x, y), delta)-trueq
        require(gap >= -TOL, "Angle comparison")
        closest_slack = min(closest_slack, gap)
        largest_slack = max(largest_slack, gap)
    # A two-dimensional witness exactly attains the comparison.
    z = math.sqrt(q0(2))
    x = np.array([math.sqrt(1+z), math.sqrt(1-z)])
    y = x*np.array([1,-1])
    root = np.sqrt([hi,lo])
    near(qhat(x*root,y*root), bound, "Sharp angle inequality")
    return dict(trials=250, delta=delta, q_atg_16d=bound,
                q_single_ordinary_16d=generalized_angle(.25,delta),
                near_slack=closest_slack, far_slack=largest_slack)


def simulate(rng, size, d, s, r, lam, sigma):
    z = (2*rng.integers(0,2,size=(size,4,d),dtype=np.int8)-1).astype(np.int16)
    T,R = signals(z)
    terminal_noise = rng.normal(0,1,size=size)
    liquidity = rng.normal(0,sigma,size=size)
    paid = (s*T + terminal_noise)
    rows = []
    for n, cost in [(1,.60), (1,.33), (2,.33), (3,.33), (5,.33)]:
        y, gross, dvalue = trade_values(n,s,r,lam)
        order = y*T
        impact = lam*(n*order+liquidity)
        dollars = order*(paid-impact)
        net = dollars-.5*r*order**2-cost
        std = float(net.std(ddof=1)/math.sqrt(size))
        estimated = float(net.mean())
        require(abs(estimated-(gross-cost)) < 6*std, "Unexpected six-s.e. simulation error")
        rows.append(dict(active=n, F=cost, analytical_gross=gross,
                         analytical_outsider=dvalue, analytical_net=gross-cost,
                         empirical_dollar=float(dollars.mean()), empirical_net=estimated,
                         standard_error=std,
                         additional_per_unit_charge_0_10=float((net-.1*np.abs(order)).mean()),
                         extra_charge_break_even=(gross-cost)/float(np.mean(np.abs(order)))))
    return rows, dict(trials=size, d=d, mean=float(T.mean()),
                      second_moment=float(np.mean(T*T)),
                      q_empty_empirical=qhat(T,R), q_empty_theory=1/d**2,
                      innovation_variance=1, liquidity_variance=sigma**2)


def potential_stress(rng):
    """Test single deviations, the selection rule, and its fee thresholds."""
    trial_count = 180
    checked_sets, worst = 0, 0.0
    for _ in range(trial_count):
        M = int(rng.integers(2,9))
        s, r, lam = np.exp(rng.uniform(-1.5,1.5,3))
        a = r + 2*lam
        def utility(X, costs, i):
            return (X[i] @ (s*T-lam*X.sum(axis=0))-r/2*(X[i]@X[i])-costs[i])
        def phi(X, costs):
            total = X.sum(axis=0)
            return (s*(T@total)-(r+lam)/2*np.sum(X*X)
                    -lam/2*(total@total)-sum(costs))
        T = rng.normal(size=12)
        T /= np.linalg.norm(T)
        X = rng.normal(size=(M,12))
        F = rng.uniform(.001,1.2,M)*s*s/(2*a)
        i = int(rng.integers(M))
        alt, changed = X.copy(), F.copy()
        alt[i], changed[i] = rng.normal(size=12), rng.random()
        error = abs((utility(X,F,i)-utility(alt,changed,i))
                    -(phi(X,F)-phi(alt,changed)))
        worst = max(worst,error)
        require(error < 1e-10, "Potential increments")
        def B(n):
            return s*s*n/(2*(r+lam+lam*n))
        candidates = {}
        for n in range(M+1):
            y, gross, _ = trade_values(n,s,r,lam)
            if n:
                prev = trade_values(n-1,s,r,lam)[-1]
                marginal = B(n)-B(n-1)
                near(marginal, math.sqrt(gross*prev), "Geometric mean threshold")
                if n>1:
                    require(prev < marginal < gross, "Strict marginal ordering")
            for group in itertools.combinations(range(M),n):
                newX = np.zeros_like(X)
                costs = np.zeros_like(F)
                newX[list(group)] = y*T
                costs[list(group)] = F[list(group)]
                candidates[group] = phi(newX,costs)
                near(candidates[group], B(n)-sum(costs), "Exact endpoint value")
                checked_sets += 1
        ordered = sorted(range(M), key=lambda j: F[j])
        chosen = tuple(sorted(i for n,i in enumerate(ordered,1)
                              if F[i] <= B(n)-B(n-1)))
        near(candidates[chosen],max(candidates.values()), "Potential-selected profile")
        require(chosen in pure_equilibria(F,s,r,lam), "Selected profile must be Nash")
    return dict(trials=trial_count, endpoint_sets=checked_sets,
                largest_absolute_increment_error=float(worst))


def relaxed_fee_checks():
    """Check the two endpoint chords on a logarithmic grid, including extreme k."""
    checked = 0
    for d,k in itertools.product([2,3,4,7,16,32,64,256,2**16],
                                  [.50001,.51,.6,.7,.75,.788675,.8,.95,.9999]):
        z = q0(d)
        xi = 2*k-1
        J = lambda x: x/(k+(1-k)*x)
        H = lambda x: price_power(k,x)
        fpot = J(z)
        fall = max(H(z), 1+xi*math.log(z))
        require(z <= fpot <= fall <= z**xi+TOL, "Endpoint fee ordering")
        q = np.exp(np.linspace(math.log(z),0,4001))
        slope = np.log(q)/math.log(z)
        require(np.all(J(q) <= 1+(fpot-1)*slope+TOL), "Potential chord")
        require(np.all(q/(k+(1-k)*q)**2 <= 1+(fall-1)*slope+TOL),
                "All-equilibria chord")
        checked += len(q)
    return dict(logarithmic_grid_points=checked)


def dense_rows_check():
    """Enumerate all two-diagonal truncations, and test the exact integer formula."""
    cases = 0
    examples = []
    for d in list(range(2,65))+[96,128,257]:
        best_sum = np.full(d*d+1,2*d+1,dtype=int)
        for h in range(1,d+1):
            for ell in range(1,d+1):
                best_sum[h*ell] = min(best_sum[h*ell],h+ell)
        best_sum = np.minimum.accumulate(best_sum[::-1])[::-1]
        for K in range(1,d*d+1):
            H = math.isqrt(4*K-1)+1
            require(H == best_sum[K], "Exact dense-row price")
            h,ell = H//2,(H+1)//2
            require(h*ell >= K and h<=d and ell<=d, "Balanced truncation")
            require((H-1)**2//4 < K, "One fewer sum-unit is insufficient")
            cases += 1
            if d in (2,16) and K in {1,2,3,5,d*d//4,d*d//2,3*d*d//4,d*d}:
                examples.append(dict(d=d,retained_pairs=K,minimum_rows=2*H,
                                     ac=h,bd=ell,achieved_pairs=h*ell))
    return dict(integer_targets=cases,examples=examples)


def selection_example():
    """A fee change leads either to private savings or shared entry."""
    s,r,lam,M = math.sqrt(10),1.,2.,8
    rows = []
    for case, fees in (("baseline",[.44]*M),("first_adopter",[.42]+[.44]*(M-1)),
                       ("industry",[.42]*M)):
        # Directly maximize net potential over group sizes.
        order = sorted(range(M),key=lambda i:fees[i])
        value = lambda n: s*s*n/(2*(r+lam+lam*n))-sum(fees[i] for i in order[:n])
        n = max(range(M+1),key=value)
        _,G,_ = trade_values(n,s,r,lam)
        chosen = tuple(sorted(order[:n]))
        require(chosen in pure_equilibria(fees,s,r,lam), "Example is Nash")
        rows.append(dict(scenario=case, first_fee=fees[0], other_fee=fees[1],
                         selected_entering=n, potential=value(n), first_gross=G,
                         first_net=G-fees[0] if 0 in chosen else 0.))
    require([x["selected_entering"] for x in rows] == [1,1,2],
            "Selection example crosses one threshold")
    require(rows[1]["first_net"]>rows[0]["first_net"]>rows[2]["first_net"]>0,
            "Savings versus crowding")
    return rows

def heterogeneous_depth():
    """Verify a constructed heterogeneous mixed equilibrium by all realized groups."""
    pi = np.array([0.,.10,.70,1.,1.])
    M = len(pi)
    s,r,sigma = math.sqrt(10),1.,2.
    def candidates(lam):
        a = r + 2*lam
        z = s/(1+lam*np.sum(pi/(a-lam*pi)))
        y = z/(a-lam*pi)
        mean = pi@y
        var = np.sum(pi*(1-pi)*y*y)
        return y,lam-s*mean/(sigma*sigma+mean*mean+var)
    lam = bisect(lambda ell:candidates(ell)[1],0.,s/(2*sigma))
    y,residual = candidates(lam)
    near(residual,0.,"Quoted slope")
    a = r+2*lam
    value = a*y*y/2
    fees = value*np.array([1.1,1.,1.,.9,.9])
    require(.5>q0(16)**(r/(r+s/sigma)), "Fee split satisfies (23)")
    probabilities = []
    first_moment, second_moment = 0., 0.
    rival = np.zeros(M)
    for group in itertools.product((0,1),repeat=M):
        group = np.asarray(group)
        prob = np.prod(np.where(group,pi,1-pi))
        order = group@y
        probabilities.append(prob)
        first_moment += order*prob
        second_moment += order*order*prob
        rival += (order-group*y)*prob
    near(sum(probabilities),1.,"Realized group mass")
    near(lam,s*first_moment/(sigma*sigma+second_moment),"Direct dealer projection")
    for i in range(M):
        near(a*y[i],s-lam*rival[i],"First-order condition")
        payoff = y[i]*(s-lam*(rival[i]+y[i]))-r*y[i]**2/2-fees[i]
        near(payoff,value[i]-fees[i],"Conditional utility")
        require((payoff>=-TOL or pi[i]==0) and (payoff<=TOL or pi[i]==1),
                "Entry complementarity")
    return dict(probability=pi.tolist(), order=y.tolist(), gross=value.tolist(),
                fee=fees.tolist(), quote=float(lam), groups=len(probabilities),
                nonzero_groups=int(np.count_nonzero(probabilities)))


def second_pure_gap():
    s,r,sigma,M,F = 1.,1.,10.,2,.475
    one = endogenous(1,1.,s,r,sigma)
    two = endogenous(2,1.,s,r,sigma)
    G1 = one["conditional_gross"]
    D1 = (s-one["impact"]*one["size"])**2/(2*(r+2*one["impact"]))
    G2 = two["conditional_gross"]
    require(G2 < F < D1 < G1 < s*s/(2*r), "Additional pure gap")
    mixed = endogenous_mix(M,F,s,r,sigma)
    near(mixed["conditional_gross"],F,"Interior mixing in second gap")
    return dict(G1=G1,G2=G2,D1=D1,mixed=mixed)


def perturbation_stress():
    """Attain (A.2) at the nontrivial boundary, and verify inactive cases."""
    checks = 0
    for rho in np.linspace(0.,.99,100):
        R = np.array([1-rho*rho, rho*math.sqrt(1-rho*rho)])
        T = np.array([1.,0.])
        near(np.linalg.norm(R-T),rho,"Perturbation norm")
        for u in np.linspace(0.,1.,101):
            target = max(math.sqrt(u*(1-rho*rho))-rho*math.sqrt(1-u),0.)**2
            X = np.array([math.sqrt(target),math.sqrt(1-target)])
            require(qhat(R,X) >= u-TOL, "Required quality against disturbed target")
            near(qhat(T,X),target,"Sharp original-direction lower bound")
            checks += 1
    return dict(two_dimensional_cases=checks)

def run(out, seed=20261220, size=200000):
    out.mkdir(exist_ok=True, parents=True)
    generators = [np.random.default_rng(x) for x in np.random.SeedSequence(seed).spawn(3)]
    s, r, lam, sigma, M = math.sqrt(10), 1., 2., 2., 8
    fee_rows = cost_grid()
    scenarios = fixed_scenarios(s,r,lam,M)
    allp, pure, mixed = depth_checks(s,r,sigma,M)
    mc, mc_input = simulate(generators[2],size,16,s,r,lam,sigma)
    chooser = np.random.default_rng(np.random.SeedSequence([seed,176]))
    selected = selection_example()
    summaries = dict(seed=seed, s=s, r=r, lam=lam, sigma=sigma, firms=M,
                     potential=potential_stress(chooser), threshold=relaxed_fee_checks(),
                     asymmetric=heterogeneous_depth(), extra_pure_gap=second_pure_gap(),
                     perturbation=perturbation_stress(), dense=dense_rows_check(),
                     binary=binary_enumeration(), signs=exact_sign_checks(generators[0]),
                     gram=gram_stress(generators[1]), flow=flow_check(),
                     diffusion=diffusion(scenarios[1]["first_net_if_active"],
                                         scenarios[2]["first_net_if_active"],.20,.95),
                     endogenous_symmetric=mixed, simulated_inputs=mc_input)
    for filename, rowset in [
        ("fixed_entry.csv",scenarios), ("endogenous_symmetric.csv",allp),
        ("potential_entry.csv",selected),
        ("endogenous_pure_candidates.csv",pure), ("cost_quality.csv",fee_rows),
        ("monte_carlo.csv",mc), ("layout_comparison.csv",summaries["flow"]["examples"])
    ]:
        dump_csv(out/filename, rowset)
    with (out/"research_checks.json").open("w",encoding="utf-8") as f:
        json.dump(summaries, f, ensure_ascii=False, indent=2)
        f.write("\n")
    print(f"Checks passed. {len(fee_rows)} cost levels, {summaries['flow']['port_cases']} port tests.")
    print(f"Wrote reproducible results to {out.resolve()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent/"results")
    parser.add_argument("--seed", type=int, default=20261220)
    parser.add_argument("--size", type=int, default=200000)
    args = parser.parse_args()
    if args.size < 1000:
        parser.error("Use at least 1000 Monte Carlo observations.")
    run(args.output, args.seed, args.size)

