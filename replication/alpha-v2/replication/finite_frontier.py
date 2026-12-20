"""Finite independent certificate for every quality threshold, dimensions 2..16.

Use Python 3.10+ with no dependencies. All inequalities use integer arithmetic.
The optional --output argument writes only a JSON result. By default print JSON.
"""
from argparse import ArgumentParser
from itertools import product
import json
from math import isqrt
from pathlib import Path

A, B = 577, 408
assert A*A == 2*B*B + 1
# alpha=A/B > sqrt(2) is an upper approximation. If D < H then
# D^sqrt(2) * R < H^sqrt(2) implies D^A * R^B < H^A.


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


def small_factors(n):
    return (k for k in range(1, isqrt(n)+1) if n % k == 0)


def moment_check():
    """Fourth moment identity on all patterns of four indices.

    Each coordinate vanishes on 4 of 8 equiprobable draws. The other
    outcomes are sqrt(2) times the four powers of i. For a nonzero
    fourfold product its magnitude is 4. Only nonzero products enter.
    """
    count = 0
    for indices in product(range(4), repeat=4):
        a, c, b, d = indices
        unique = sorted(set(indices))
        tally = [0]*4
        for phases in product(range(4), repeat=len(unique)):
            u = dict(zip(unique, phases))
            tally[(-u[a]+u[c]+u[b]-u[d]) % 4] += 1
        rhs = int(a == c and b == d) + int(a == b and c == d)
        check(tally[1] == tally[3] and
              4*(tally[0]-tally[2]) == rhs * 8**len(unique), indices)
        count += 1
    return count


def nested_bound(d, r, strong, diagonal):
    # One endpoint is incident to a strong edge of size 'strong' and
    # a diagonal of size 'diagonal'. No weak edge. The other term
    # contributes slice rank at most r. Use nested orthogonal bases.
    prior, result, groups = 0, 0, []
    for k in range(diagonal+1):
        n = max(0, d-(diagonal-k)*strong)
        rank = min(d, r+k*(r//diagonal))
        result += (n-prior)*rank
        groups.append([n-prior, rank])
        prior = n
    check(prior == d, ("incomplete flag", d, r, strong, diagonal))
    return result, groups


def dimension(d):
    targets = sorted({i*j for i in range(d+1) for j in range(1,d+1)})
    record = {"d": d, "intervals": len(targets)-1,
              "preliminary_r": 0, "raw_layouts": 0,
              "physical_survivors": [], "nested_survivors": 0}
    for P, H in zip(targets, targets[1:]):
        K, HA = P+1, H**A
        check(4*K >= 3*H, ("gap", d, P, H))
        # One term. r=D*E is the low raw cut rank. If any perimeter
        # edge is used, T>=E and, if E=1, T>=2. Check only cheapest T.
        # For E=T=1 two diagonals truncate to ranks <=d and their
        # product is a member of 'targets' below H, necessarily <=P.
        for r in range(K, H):
            for E in range(1, r+1):
                if r % E:
                    continue
                D, T = r//E, max(2, E)
                check(D**A * (E*T)**B >= HA, ("one term", d,P,H,r,E))
        # Three or more. Its two possible endpoint bounds decrease with
        # m over the feasible range. At m=3, 6*H/16^(1/sqrt(2)) < 3H/2
        # <= 2K. The remaining endpoint requires 3(1+H^sqrt(2)/16)<2K.
        if HA > 16**B:
            check(2*K > 3 and 3**B*HA < (16*(2*K-3))**B,
                  ("at least three terms", d,P,H))
        # Two terms. Use the larger of the two raw low cut ranks r.
        for r in range(1, H):
            if 4**B * r**A >= HA:
                break
            check(2*r < K, ("aligned low cuts", d,P,H,r))
            if 4*r*r <= P:  # quantitative slice inequality
                continue
            # E is the weak edge product. Since t>=K-r, it is necessary
            # that (4(K-r))^B r^(A-B) E^(2B-A) < H^A.
            base = (4*(K-r))**B * r**(A-B)
            if base >= HA:
                continue
            record["preliminary_r"] += 1
            check(base * 2**(2*B-A) >= HA, ("E could exceed 1", d,P,H,r))
            # Thus E=1, D=r. Enumerate integral strong products, then
            # the two unordered pairs of factors for strong and diagonal.
            T = (K-r+r-1)//r
            while (4*T)**B * r**A < HA:
                record["raw_layouts"] += 1
                for p in small_factors(r):
                    for v in small_factors(T):
                        if d*p*v+r < K:
                            continue
                        ceiling, groups = nested_bound(d,r,v,p)
                        record["physical_survivors"].append(
                            dict(P=P,H=H,D=r,E=1,T=T,
                                 diagonal=[p,r//p],strong=[v,T//v],
                                 slice_groups=groups,upper_d2q=ceiling))
                        if ceiling > P:
                            record["nested_survivors"] += 1
                        check(ceiling <= P, ("unresolved", d,P,H,r,T,p,v))
                T += 1
    return record


def verify():
    moments = moment_check()
    rows = [dimension(d) for d in range(2,17)]
    return {"upper_exponent": [A,B], "fourth_moment_checks": moments,
            "intervals": sum(x["intervals"] for x in rows),
            "unresolved": sum(x["nested_survivors"] for x in rows),
            "dimensions": rows}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    s = json.dumps(verify(),indent=2) + "\n"
    if args.output:
        args.output.write_text(s,encoding="utf-8",newline="\n")
    else:
        print(s,end="")

