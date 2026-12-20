"""Integer certificate for the deterministic peak tariff, manuscript Appendix D.
Only the display widths and auxiliary numerical checks use floating point.
No enumeration of local coefficients. Proof of the rank tests is in Appendix D.
"""
import argparse
import csv
from collections import Counter
from functools import lru_cache
import json
from math import isqrt, log2, isclose, sqrt
from fractions import Fraction
from pathlib import Path


def require(truth, explanation):
    if not truth:
        raise ArithmeticError(explanation)


@lru_cache(maxsize=None)
def quota(H, D, m):
    """Largest J >= 0 with D^99 (4^(m-1) J)^70 < H^99.
    With H>D and sqrt(2) < 99/70, this includes every cheaper layout.
    """
    multiplier = D**99 * 4**(70*(m-1))
    limit = H**99
    lo, hi = 0, 1
    while multiplier * hi**70 < limit:
        lo, hi = hi, 2*hi
    while hi-lo > 1:
        mid = (lo+hi)//2
        if multiplier * mid**70 < limit:
            lo = mid
        else:
            hi = mid
    require(multiplier*lo**70 < limit <= multiplier*(lo+1)**70,
            ('integer boundary', H, D, m))
    return lo


@lru_cache(maxsize=None)
def smaller_factor(n):
    return next(i for i in range(isqrt(n), 0, -1) if n % i == 0)


def interval(d, P, H, count, survivors):
    """Exclude every cheaper layout with scaled quality d^2 q > P."""
    K = P+1
    m = 1
    while quota(H, 1, m):
        for D in range(1, H):
            J = quota(H, D, m)
            if not J:
                break
            cap = D*isqrt(J)
            if m == 1:
                count['single'] += 1
                # J=1 gives pure diagonals, each locally capped at d.
                require(J == 1 or cap < K, ('single', d, P, H, D, J))
            elif m >= 3:
                count['at_least_three'] += 1
                require(m*D*(1+J) < 2*K, ('many', d, P, H, m, D, J))
            else:
                count['double'] += 1
                require(2*cap < K, ('same cut', d, P, H, D, J))
                # Either term can be the one with larger small cut r.
                for E in range(1, 1+isqrt(J)):
                    r = D*E
                    if (2*r)**2 <= P:
                        continue
                    for L in range(max(E, (K-r+D-1)//D), 1+J//E):
                        count['after_slice'] += 1
                        h = smaller_factor(D)*smaller_factor(E*L)
                        if h*d+r < K:
                            continue
                        count['after_site'] += 1
                        survivors.append([d, P, H, D, E, L, h])
        m += 1


def last_case(cases):
    require(cases == [[16, 225, 240, 9, 1, 25, 15]], ('remaining cases', cases))
    d, P, H, D, E, L, h = cases[0]
    decompositions = []
    for a in range(1, 1+isqrt(D)):
        for b in range(1, 1+isqrt(L)):
            if D % a == 0 and L % b == 0 and d*a*b + D*E > P:
                decompositions.append([a, D//a, b, L//b])
    require(decompositions == [[3, 3, 5, 5]], decompositions)
    # The AC-label flag has blocks of dimension at most five. The other
    # term has rank at most 9 in some adjacent split, hence on each slice.
    lengths = [d-3*5, 5, 5, 5]
    caps = [min(d, 9+3*j) for j in range(4)]
    bound = sum(a*b for a,b in zip(lengths, caps))
    require(bound == 224 and bound <= P, bound)
    return dict(case=cases[0], factors=decompositions[0], lengths=lengths,
                ranks=caps, scaled_quality_cap=bound)


def crosscheck(path, intervals):
    with (path/'cost_quality.csv').open(encoding='utf8',newline='') as f:
        original = list(csv.DictReader(f))
    require(len(original)==257, 'expected 257 rows')
    for i, row in enumerate(original):
        require(float(row['required_quality']) == i/256, ('grid', i))
        H = 0 if not i else next(b for a,b in intervals if a<i<=b)
        require(int(row['retained_ac'])*int(row['retained_bd'])==H, ('labels',i))
        price = 0 if not H else .3+.3*log2(H)/8
        require(isclose(price, float(row['upper_cost']), abs_tol=1e-13, rel_tol=1e-13), ('price',i))
    return len(original)


def check_average():
    """Independent numerical check of the lower hull and best response in D.3.
    Use the full grid of attainable score levels, not only the three vertices.
    """
    vertices=responses=0
    for d in range(2,17):
        levels=sorted({h*l for h in range(1,d+1) for l in range(h,d+1)})
        w=1/(d*d)
        for f in [w/4,w/2,w,1.1*w,.5,.8]:
            # Normalize the full price to one.
            curve=[(0.,0.)]+[(h/(d*d),f+(1-f)*log2(h)/(2*log2(d))) for h in levels]
            hull=[]
            for q,cost in curve:
                while len(hull)>=2:
                    x,y=hull[-2]
                    a,b=hull[-1]
                    if (cost-b)*(a-x)>(b-y)*(q-a)+1e-14:
                        break
                    hull.pop()
                hull.append((q,cost))
            require([x for x,y in hull] == ([0.,1.] if f>=w else [0.,w,1.]),
                    ('average cost',d,f,hull))
            vertices+=1
            for G in [0., .25,.6,1.,1.04,1.5,2.,20.,f/w,(1-f)/(1-w)]:
                best=max(G*q-price for q,price in curve)
                benchmark=max(0.,G*w-f,G-1.)
                require(abs(best-benchmark)<2e-12, ('gross',d,f,G,best,benchmark))
                responses+=1
    outsider=Fraction(36,100)
    fee=Fraction(1,1000)
    gain=outsider/256-fee
    require(gain==Fraction(13,32000) and outsider<Fraction(3,5),gain)
    return dict(lower_hulls=vertices, best_responses=responses, outsider_gain=str(gain),
                outsider_gain_decimal=float(gain))


def main(dest, path):
    dest.mkdir(parents=True,exist_ok=True)
    require(99**2>2*70**2, 'rational upper endpoint')
    totals=Counter()
    per_dimension={}
    survivors=[]
    intervals=[]
    with (dest/'finite_costs.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['d','lower_open','upper_closed','denominator','h','l','width','width_fraction'])
        for d in range(2,17):
            fits={h*l:(h,l) for h in range(1,d+1) for l in range(h,d+1)}
            points=[0]+sorted(fits)
            c=Counter(dict(intervals=len(fits),single=0,double=0,at_least_three=0,
                           after_slice=0,after_site=0))
            for P,H in zip(points,points[1:]):
                interval(d,P,H,c,survivors)
                h,l=fits[H]
                require(1<=h<=l<=d and h*l==H, ('construct',d,H))
                w.writerow([d,P,H,d*d,h,l,sqrt(2)*log2(H),log2(H)/(2*log2(d))])
                if d==16:
                    intervals.append((P,H))
            per_dimension[str(d)]=dict(c)
            totals.update(c)
    last=last_case(survivors)
    n=crosscheck(path,intervals)
    report=dict(status='pass', method='integer upper exponent 99/70', totals=dict(totals),
                by_d=per_dimension, exception=last, original_rows_checked=n,
                average_cost=check_average())
    (dest/'finite_audit.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8',newline='\n')
    print('Integer verification:',dict(totals),'last bound:',last['scaled_quality_cap'])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--results', type=Path, default=Path(__file__).resolve().parent/'results')
    args=parser.parse_args()
    main(args.out,args.results)
