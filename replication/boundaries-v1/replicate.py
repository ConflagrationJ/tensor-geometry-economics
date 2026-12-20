"""Reproduce the tables, figure and independent checks in this paper.
Run Python 3.10+ with no third-party packages. All output is local.
The default directory is results/ beside this script.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import math
import random
from decimal import Decimal, getcontext
from fractions import Fraction as F
from pathlib import Path

getcontext().prec = 55


def dec(a):
    return Decimal(a.numerator) / a.denominator


def field(z):
    return str(z) if isinstance(z, F) else z


def csvfile(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        writer.writerows([[field(z) for z in row] for row in rows])


class Contract:
    """v, h sorted by decreasing unit value, focal task first."""
    def __init__(self, v, h, theta, gain):
        self.v, self.h = list(map(F, v)), list(map(F, h))
        self.theta, self.gain = F(theta), F(gain)
        self.m = len(self.v) - 1
        assert all(x > y for x, y in zip(self.v, self.v[1:] + [0]))
        assert len(self.h) == len(self.v) and min(self.h) > 0
        assert 0 < self.theta < 1 and self.gain > 0
        self.a = [F(0)] + list(itertools.accumulate(self.h[1:]))
        self.b = [x + self.h[0] for x in self.a]
        self.total = self.b[-1]
        self.knots = sorted(set(self.a + self.b))
        self.segs = []
        for left, right in zip(self.knots, self.knots[1:]):
            mid = (left + right) / 2
            v1 = next(self.v[j] for j, b in enumerate(self.b) if mid < b)
            v2 = next((self.v[j] for j, a in enumerate(self.a) if mid < a), F(0))
            self.segs.append((left, right, v1, (1-self.theta)*v1+self.theta*v2))

    def savings(self, k, start=0):
        y = F(0)
        for v, h in zip(self.v[start:], self.h[start:]):
            z = min(k, h)
            y += z * v
            k -= z
            if not k:
                return y
        return y

    def capacity(self, t, mode):
        assert mode in (2, 3) and t > 0
        return sum((max(F(0), min(b, row[mode]/t)-a)
                    for row in self.segs for a, b in [row[:2]]), F(0))

    def compare(self, t):
        a, b = [self.capacity(t, mode) for mode in (2, 3)]
        loss = self.savings(a) - self.savings(b) - t*(a*a-b*b)/2
        assert a >= b and loss >= 0
        return a, b, loss, loss-self.gain

    def candidates(self, t, model):
        """Independent maximization over knots and every possible critical point.
        All payoff comparisons use rational numbers, including the first-order tests.
        """
        w = self.theta if model == 3 else F(0)
        choices = set(self.knots)
        for x, y in itertools.product(self.v, self.v[1:]+[F(0)]):
            k = (x*(1-w)+y*w)/t
            if k <= self.total:
                choices.add(k)
        def score(k):
            return ((1-w)*self.savings(k)+w*self.savings(k, 1)-t*k*k/2)
        return max(choices, key=score)

    def breaks(self):
        return sorted({p/z for row in self.segs for z in row[:2] if z > 0
                       for p in row[2:]} | {F(0)})

    def min_license(self, t):
        k = self.capacity(t,2)
        slope = next(row[2] for row in self.segs if row[0]<k<=row[1])
        need = (t*k-(1-self.theta)*slope)/self.theta
        if need <= 0:
            return F(0)
        alt = sum((h for h,v in zip(self.h[1:],self.v[1:]) if v>=need),F(0))
        return max(F(0), k-alt)

    def licensed_best_response(self, t, rights):
        """Enumerate all kinks and stationary points given an initial licence."""
        alt = Contract(self.v,[rights]+self.h[1:], self.theta, self.gain) if rights else None
        cand = set(self.knots)
        cand.update(x+rights for x in self.a)
        for x,y in itertools.product(self.v,self.v+[F(0)]):
            k = ((1-self.theta)*x + self.theta*y)/t
            if k <= self.total:
                cand.add(k)
        def objective(k):
            fallback = alt.savings(k) if alt else self.savings(k,1)
            return (1-self.theta)*self.savings(k)+self.theta*fallback-t*k*k/2
        return max(cand, key=objective)

    def score_poly(self, t, mode):
        """Coefficients of t times true surplus at the investment chosen in mode.
        Within one open price interval this polynomial has degree at most two.
        """
        k = self.capacity(t, mode)
        if k in self.knots:
            return -k*k/2, self.savings(k), F(0)
        v = next(row[2] for row in self.segs if row[0] < k < row[1])
        p = t*k
        return F(0), self.savings(k)-v*k, p*v-p*p/2

    def polynomial_pieces(self):
        grid = self.breaks()
        for lo, hi in zip(grid, grid[1:] + [None]):
            test = (lo+hi)/2 if hi else lo+1
            w = tuple(i-o for i, o in zip(self.score_poly(test, 2),
                                          self.score_poly(test, 3)))
            coeff = w[0], w[1]-self.gain, w[2]
            for u in (test, (lo+test)/2, (test+hi)/2 if hi else test+1):
                assert coeff[0]*u*u + coeff[1]*u + coeff[2] == u*self.compare(u)[3]
            yield lo, hi, coeff

    def count_cost_bands(self):
        """Count strict components without a numerical grid or computing any roots."""
        return count_positive_bands(self.polynomial_pieces())

    def count_share_bands(self,t):
        """Vary theta with gamma fixed. Reconstruct each quadratic by interpolation."""
        gamma = self.theta*(2-self.theta)/(2*self.gain)
        grid = {F(0), F(1)}
        segments = []
        for lo,hi,v,p in self.segs:
            gap=(v-p)/self.theta
            segments.append((lo,hi,v,gap))
            if gap>0:
                for endpoint in (lo,hi):
                    u=(v-endpoint*t)/gap
                    if 0 < u < 1:
                        grid.add(u)
        ki=self.capacity(t,2)
        fi=self.savings(ki)-t*ki*ki/2
        def net(theta):
            ko=sum((max(F(0),min(hi,(v-gap*theta)/t)-lo)
                    for lo,hi,v,gap in segments),F(0))
            return fi-self.savings(ko)+t*ko*ko/2-theta*(2-theta)/(2*gamma)
        def pieces():
            cuts=sorted(grid)
            for lo,hi in zip(cuts,cuts[1:]):
                left,right,mid=net(lo),net(hi),net((lo+hi)/2)
                a=2*(left+right-2*mid)
                b=right-left-a
                assert net((3*lo+hi)/4)==left+b/4+a/16
                # Use local coordinate (share-lo)/(hi-lo) on every piece.
                yield F(0),F(1),(a,b,left)
        return count_positive_bands(pieces())

    def simple_roots(self):
        """For the illustrated parameters only. Reject ties at grid points or tangencies."""
        roots = []
        for lo, hi, (a,b,c) in self.polynomial_pieces():
            if lo:
                assert self.compare(lo)[3] != 0
            if a == 0:
                assert b != 0 or c != 0
                cand = [dec(-c/b)] if b else []
            else:
                disc = b*b-4*a*c
                assert disc != 0
                cand = [(-dec(b)+sign*dec(disc).sqrt())/(2*dec(a))
                        for sign in (-1,1)] if disc > 0 else []
            for root in cand:
                if root > dec(lo) and (hi is None or root < dec(hi)):
                    refined = F(root)
                    assert abs(self.compare(refined)[3]) < F(1,10**47)
                    roots.append(root)
        return sorted(roots)


def count_positive_bands(pieces):
    """Evaluate at knots, stationary points, and the terminal sign at infinity.
    Each intervening interval is monotone. A zero minimum separates two bands.
    Adjacent pieces may use different affine coordinates but must join continuously.
    """
    values=[]
    for lo,hi,(a,b,c) in pieces:
        def poly(x):
            return a*x*x+b*x+c
        if not values:
            values.append(poly(lo))
        else:
            assert values[-1]==poly(lo)
        if a:
            vertex=-b/(2*a)
            if vertex>lo and (hi is None or vertex<hi):
                values.append(poly(vertex))
        values.append(poly(hi) if hi is not None else a or b or c)
    return sum(x<=0<y for x,y in zip([F(0)]+values,values))


def example():
    return Contract(["1","0.4"], ["1","0.9"], "0.5", "0.035")


def witness_family(m,r):
    theta = F(1,4)
    delta = theta/(8*(m+1))
    gain = theta*delta*3/2
    model = Contract(range(m+1, 0, -1), [1]+[1-delta]*r+[1]*(m-r), theta, gain)
    tests = []
    for j in range(m+1):
        v, b = model.v[j], model.b[j]
        tests.append(("wide", (v-theta)/(b-2*delta), True))
        if j < r:
            a = model.a[j+1]
            tests.extend([("entry", (v-theta)/a, False),
                          ("overlap", (v-2*theta)/a, True),
                          ("common", (v-1)/b, False)])
        elif j < m:
            tests.append(("common", (v-1)/b, False))
    rows = []
    last = None
    for name, t, make in tests:
        assert last is None or t < last
        last = t
        ki, ko, L, D = model.compare(t)
        assert (D > 0) == make and D != 0
        rows.append((m, r, name, delta, gain, t, ki, ko, L, D))
    assert sum(row[-1] > 0 for row in rows) == m+r+1
    return rows


def share_family(m,r):
    """Exactly r+1 separate make regions as the supplier's bargaining share varies."""
    d = [F(1,2)+F(i,2*(m+1)) for i in range(m+2)]
    roots = [2/(1+4*x*x) for x in d]
    R = [u*x for u,x in zip(roots,d)]
    e = [F(1)]+[(R[i]+R[i+1])/2 for i in range(1,r+1)]
    h = [F(1)]+[e[i-1]-e[i] for i in range(1,r+1)]+[F(1)]*(m-r)
    v = [F(1)]+[1-x for x in d[1:-1]]
    tests = [("start", roots[r+1]/2, -1)]
    for i in range(r,0,-1):
        tests.extend([("crossing", roots[i+1], 0), ("entry",e[i]/d[i+1],1),
                      ("exit",e[i]/d[i],-1)])
    tests.extend([("crossing",roots[1],0),("end",(roots[1]+1)/2,1)])
    rows, last = [], 0
    for name,theta,sign in tests:
        assert last < theta < 1
        last = theta
        gain = theta*(2-theta)/8
        c = Contract(v,h,theta,gain)
        ki,ko,L,D = c.compare(F(1))
        assert ki == 1 and ((D>0)-(D<0)) == sign
        rows.append((m,r,name,theta,gain,ki,ko,L,D))
    assert sum(row[-1]>0 for row in rows)==r+1
    return rows


def direct_value(v, h, budget):
    """Vertex enumeration for the fractional knapsack, independent of sorting."""
    best = F(0)
    for order in itertools.permutations(range(len(h))):
        remaining, value = budget, F(0)
        for i in order:
            z = min(remaining, h[i])
            remaining -= z
            value += v[i]*z
        best = max(best, value)
    return best


def random_checks(trials=180):
    rng = random.Random(46217)
    n_candidates, n_duals, n_big, lic = 0, 0, 0, 0
    for it in range(trials):
        m = rng.randrange(5)
        theta = F(rng.randint(1,19),20)
        h = [F(rng.randint(1,10), 4) for _ in range(m+1)]
        if it % 2:
            h[0] = min(h)
        v = sorted(rng.sample(range(1,20),m+1), reverse=True)
        c = Contract(v,h,theta,F(1,20))
        for _ in range(6):
            t = F(rng.randrange(1,601), 32)
            ki,ko,L,D = c.compare(t)
            assert ki == c.candidates(t, 2)
            assert ko == c.candidates(t, 3)
            n_candidates += 2
            z = c.min_license(t)
            assert 0 <= z <= h[0]
            for amount in sorted({z/2, z, (z+h[0])/2}):
                assert (c.licensed_best_response(t,amount)==ki) == (amount>=z)
                lic += 1
            if min(h) == h[0]:
                bands = []
                for j in range(m+1):
                    lower = c.v[j+1] if j < m else F(0)
                    p = (1-theta)*c.v[j]+theta*lower
                    if p < t*c.b[j] and t*c.a[j] < c.v[j]:
                        bands.append((j,p))
                assert len(bands) == int(ki>ko)
                if bands:
                    j,p = bands[0]
                    assert ko == max(c.a[j],p/t)
                    assert ki == min(c.b[j],c.v[j]/t)
                    assert L == (ki-ko)*(c.v[j]-t*(ki+ko)/2)
                n_big += 1
        k = F(rng.randrange(1,121), 16)
        dual = min(q*k+sum(z*max(0,u-q) for u,z in zip(c.v,c.h))
                   for q in c.v+[F(0)])
        assert dual == direct_value(c.v,c.h,k) == c.savings(k)
        n_duals += 1
        r=sum(z<h[0] for z in h[1:])
        assert c.count_cost_bands() <= 1+m+r
        assert c.count_share_bands(t) <= 1+r
    return n_candidates, n_duals, n_big, lic


def triangle_construction(w):
    """Enumerate the nonzero paths surviving all three local pair filters."""
    k = math.isqrt(w-1)+2
    m = 1<<k
    length = (2*m)**k
    layers = {}
    for digits in itertools.product(range(m), repeat=k):
        total = sum(d*d for d in digits)
        z = 1+sum(d*(2*m)**i for i,d in enumerate(digits))
        layers.setdefault(total,[]).append(z)
    S = max(layers.values(), key=len)
    assert len(S)*length >= 1<<(2*w)
    assert 3*length <= 2**(w+math.ceil(5*math.sqrt(w))+8)
    assert all(x==y or x+y!=2*z for x,y,z in itertools.product(S,repeat=3))
    # Interleave starts and slopes to exercise cross-label combinations.
    triples = list(itertools.islice(
        ((i,i+s,i+2*s) for i,s in itertools.product(range(1,length+1),S)),
        1<<(2*w)))
    A, B, C = {}, {}, {}
    for n,(i,j,l) in enumerate(triples):
        A[i,j], B[j,l], C[i,l] = n,n,n
    assert len(A)==len(B)==len(C)==1<<(2*w)
    hits = []
    for (i,j),a in A.items():
        for (j2,l),b in B.items():
            if j2==j and (i,l) in C:
                assert a==b==C[i,l]
                hits.append(a)
    assert sorted(hits) == list(range(len(triples)))
    return w,k,len(S),len(triples),len(hits)


def arithmetic_check():
    """Finite-grid examples at the two shadow-price breakpoints of a two-task job."""
    n = 20000
    prices = [F(1),F(2,5)]
    h = [F(1),F(9,10)]
    direct = [2-v for v in prices]
    eps, B, Q, calls = 2**(-10), 2, 400, 4
    alpha = math.log2(1+3*eps)
    beta = B/(B+Q)
    theta = 1-alpha-beta
    ent = -sum(p*math.log2(p) for p in (alpha,beta,theta))
    base = 4*sum(h)
    rows = []
    for k in [F(0),F(1,2),F(1),F(3,2),sum(h)]:
        value = direct_value(prices,h,k)
        opt = base-value
        lb = -math.inf
        for price in prices+[F(0)]:
            tilt = sum(y*max(v-price,0) for y,v in zip(h,prices))
            # a + b0 + b1 = 3 is an upper bound on the point width.
            error = (alpha+beta)*float(tilt)/theta + 3*(math.log2(calls)+ent/theta)/n
            lb = max(lb, float(base-tilt-price*k)-error)
        remaining = k
        ub = base
        for z,v,c in zip(h,prices,direct):
            u = int(n*min(remaining,z))
            remaining -= F(u,n)
            w = max(0, u-math.ceil(5*math.sqrt(u)+8))
            k0 = math.isqrt(w-1)+2 if w else 0
            actual = k0*k0 + k0 + math.log2(3) if w else 0
            assert actual <= u
            ub -= (4*w-(2+c)*actual)/n
        assert lb <= float(opt)+1e-10 and float(ub) >= float(opt)-1e-10
        rows.append((n,k,f"{lb:.8f}",f"{float(opt):.8f}",f"{float(ub):.8f}"))
    return rows


def generate_plots(folder, model, roots):
    # The plotting axes are fixed only for the paper's example. TikZ draws all text.
    xmin, xmax = .07, 1.38
    def px(t): return 11.65*(float(t)-xmin)/(xmax-xmin)
    def py(d): return 3.30*float(d)/.11
    samples = set([F(i,1000) for i in range(70,1381,3)] + [F("1.38")])
    samples.update(x for x in model.breaks() if xmin<x<xmax)
    samples.update(F(x) for x in roots)
    rows = []
    for t in sorted(samples):
        ki,ko,L,D = model.compare(t)
        rows.append(tuple(float(x) for x in (t,ki,ko,L,D)))
    csvfile(folder/"profile.csv", ["t","K_I","K_O","loss","loss_minus_gain"],rows)
    text = [r"\begin{tikzpicture}[x=1cm,y=1cm,line cap=round,line join=round]",
            r"\small"]
    for left,right in zip(roots[0::2], roots[1::2]):
        text.extend([f"\\fill[teal!10] ({px(left):.6f},0) rectangle ({px(right):.6f},3.32);",
                     f"\\node[teal!65!black] at ({(px(left)+px(right))/2:.6f},3.62) {{$I$}};"])
    for y in (0,.025,.05,.075,.1):
        text.append(f"\\draw[black!15] (0,{py(y):.4f}) -- (11.65,{py(y):.4f});")
        text.append(f"\\node[left] at (0,{py(y):.4f}) {{$ {y:g} $}};")
    for x in (.1,.3,.5,.7,.9,1.1,1.3):
        text.append(f"\\draw ({px(x):.4f},0)--++(0,-.07) node[below] {{$ {x:g} $}};")
    text.extend([r"\draw[black!60] (0,3.32) -- (0,0) -- (11.65,0) node[right] {$t$};",
                 r"\node[above right] at (-.9,3.25) {$L(t)$};",
                 r"\draw[orange!90!black,thick,dashed] (0,1.05)--(11.65,1.05);",
                 r"\node[fill=white,inner sep=1pt,text=orange!65!black] at (3.23,1.05) {$J=0.035$};"])
    coords = " ".join(f"({px(t):.5f},{py(L):.5f})" for t,ki,ko,L,D in rows)
    text.append("\\draw[blue!44!black,very thick] plot coordinates {"+coords+"};")
    for u in roots:
        text.append(f"\\fill[black] ({px(u):.5f},1.05) circle (1.6pt);")
    text.extend([r"\end{tikzpicture}",""])
    (folder/"switches.tikz").write_text("\n".join(text),encoding="utf8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "results")
    folder = parser.parse_args().out
    folder.mkdir(exist_ok=True, parents=True)
    model = example()
    roots = model.simple_roots()
    assert len(roots)==6
    assert model.count_cost_bands()==3
    # A tie at an isolated local minimum separates strict components.
    assert count_positive_bands([(F(0),F(2),(F(1),F(-2),F(1)))])==2
    for th in (F(2,5),F(32,65),F(8,13)):
        cm=Contract([1,F(1,4)],[1,F(37,65)],th,th*(2-th)/8)
        assert cm.compare(F(1))[-1]==0
        assert cm.count_share_bands(F(1))==2
    csvfile(folder/"roots.csv", ["interval","lower_t","upper_t"],
            [(i+1,l,r) for i,(l,r) in enumerate(zip(roots[::2],roots[1::2]))])
    csvfile(folder/"pieces.csv",["t_lower","t_upper","quadratic","linear","constant"],
            [(l, u if u is not None else "infinity", *q) for l,u,q in model.polynomial_pieces()])
    tvals=[F(1,10),F(9,50),F(1,2),F(5,9),F(7,9),F(19,20),F(3,2)]
    rows=[(t,*model.compare(t)) for t in tvals]
    assert [r[-1]>0 for r in rows] == [False,True,False,True,False,True,False]
    csvfile(folder/"example.csv",["t","K_I","K_O","loss","loss_minus_gain","min_license"],
            [(*row,model.min_license(row[0])) for row in rows])
    family=[row for m in range(17) for r in range(m+1) for row in witness_family(m,r)]
    csvfile(folder/"family.csv",["m","r","test","delta","gain","t","K_I","K_O",
                                  "loss","loss_minus_gain"],family)
    shares=[row for m in range(17) for r in range(m+1) for row in share_family(m,r)]
    csvfile(folder/"shares.csv",["m","r","test","share","gain","K_I","K_O",
                                 "loss","loss_minus_gain"],shares)
    checks=random_checks()
    triangles = [triangle_construction(w) for w in range(1,5)]
    csvfile(folder/"triangles.csv",["w","k","layer_size","target_size","valid_paths"],triangles)
    csvfile(folder/"finite.csv",["n","K","lower_bound","limit","upper_bound"],arithmetic_check())
    generate_plots(folder,model,roots)
    messages=["PASS",f"Capacity maximizers independently checked: {checks[0]}",
              f"Dual vs exhaustive allocation: {checks[1]}",f"Long-task formula comparisons: {checks[2]}",
              f"Conditional licence checks: {checks[3]}",
              f"Strict cost witnesses, all 0 <= r <= m <= 16: {len(family)}",
              f"Share checks, all 0 <= r <= m <= 16: {len(shares)}",
              f"Share checks at exact crossings: {sum(row[-1]==0 for row in shares)}",
              "Rational strict component counts: 180 cost and 180 bargaining-share problems",
              "Hand example: ties at 2/5, 32/65 and 8/13",
              "Coordinate construction: w = 1,...,4", "Six sample crossing values:"]
    messages.extend(f"{u:.12f}" for u in roots)
    report = "\n".join(messages)
    (folder/"verification.txt").write_text(report+"\n",encoding="utf8")
    print(report)


if __name__ == "__main__":
    main()

