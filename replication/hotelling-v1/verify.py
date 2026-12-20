"""Independent checks for 'When a higher input price restores duopoly in a Hotelling market'.

Python 3.10 or later, standard library only. Run with python verify.py.
Optional --output FOLDER writes text and CSV results there. No network calls.
The checks below illustrate and stress-test claims. They do not certify a theorem
or implement the arithmetic tensor geometry preprint.
"""
from __future__ import annotations

import argparse
import csv
import itertools as it
import math
import random
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path

B = Q(1, 2)
ROOT = (math.sqrt(97) - 7) / 4
TOL = 3e-11


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def near(a, b, tol=TOL):
    return abs(a - b) <= tol * (1 + abs(a) + abs(b))


def metric(prices):
    """Order of edges is AB, AC, BC."""
    x, y, z = prices
    d = (min(x, y+z), min(y, x+z), min(z, x+y))
    M, P = max(d), sum(d)/2
    return d, M, P, 2*(P-M)


def wire_projection(rate, active, pair):
    return tuple(rate if i in pair else active for i in range(3))


def check_geometry():
    """Every small tariff triple, all 3 orientations of the retained pair."""
    tests = 0
    for costs0 in it.product(range(1, 10), repeat=3):
        costs = tuple(map(Q, costs0))
        d, M, P, g = metric(costs)
        lam = (P-d[2], P-d[1], P-d[0])
        check(min(lam) >= 0 and sum(lam) == P and 0 <= g <= M, "dual signs")
        for e, (i, j) in enumerate(it.combinations(range(3), 2)):
            check(lam[i]+lam[j] == d[e] <= costs[e], "dual edge constraint")
            for n in range(1, 7):
                for k in range(n+1):
                    cut = wire_projection(n, k, (i,j))
                    v = sum(x*y for x, y in zip(lam, cut))
                    check(v == k*P + (n-k)*d[e], "mixed diagonal weight")
                    tests += 1
        check(g == min(sum(d)-2*x for x in d), "cheapest detour")
    return tests


def check_workloads():
    """Construct the service by matching raw strings, independently of the factorization."""
    designs = 0
    for n in range(1, 5):
        N = 1 << n
        smallest = {}
        for s in it.product([-1, 0, 1], repeat=n):
            k = sum(z != 0 for z in s)
            active = sum((z != 0) << h for h,z in enumerate(s))
            flip = sum((z == 1) << h for h,z in enumerate(s))
            rest = (N-1) ^ active
            support = set()
            for a,b,c in it.product(range(N), repeat=3):
                if not (a & active == b & active == (c ^ flip) & active):
                    continue
                u,v,w = a & rest,b & rest,c & rest
                if (u == v and w == 0) or (u == w and v == 0) or (v == w and u == 0):
                    support.add((a,b,c^flip))
            H,m = 1 << k, 1 << (n-k)
            check(len(support) == H*(3*m-2), "support size")
            product = set()
            for p in range(N):
                if p & rest: continue
                for q in range(N):
                    if q & active: continue
                    for blank in range(3):
                        product.add(tuple(p if i == blank else (p | q) for i in range(3)))
            check(product == support, "factorization after relabelling")
            for i in range(3):
                j,r = [t for t in range(3) if t != i]
                columns = {(v[j], v[r]) for v in support}
                rows = {v[i] for v in support}
                check(len(columns) == len(support) and len(rows) == N, "full cut rank")
                retained = {v for v in support if m==1 or
                            (not (v[i] & rest) and (v[j] & rest) and (v[r] & rest))}
                check(len(retained) == H*max(1,m-1), "projected support")
                check(4*len(retained) >= len(support), "projected norm")
                for site in range(3):
                    counts = Counter(v[site] for v in retained)
                    check(len(counts)==(H if site==i else H*max(1,m-1)), "cut of projection")
                    check(len(set(counts.values()))==1, "flat rows of projection")
            # Optional strengthening of the matching rule adds full matches on suffixes.
            enlarged = support | {(i,i,i) for i in range(N)}
            keep = {v for v in enlarged if m==1 or all(j & rest for j in v)}
            check(len(keep) == H*max(1,m-1) and all(a==b==c for a,b,c in keep),
                  "full matches recover a three-site diagonal")
            check(5*len(keep) >= len(enlarged), "full match norm")
            smallest[sum(s)] = min(k,smallest.get(sum(s), n))
            designs += 1
        check(smallest == {i:abs(i) for i in range(-n,n+1)}, "minimal refinement")
    return designs


def check_triangle():
    """Implement local pair filters, with explicit shells and selected outputs."""
    trials = 0
    for b,q in [(2,2), (2,3), (3,2), (2,4)]:
        base, L = 2*b, (2*b)**q
        shells = defaultdict(list)
        for digits in it.product(range(b), repeat=q):
            shells[sum(z*z for z in digits)].append(1+sum(x*base**i for i,x in enumerate(digits)))
        S = set(max(shells.values(), key=len))
        check(len(S)*(1+q*(b-1)**2) >= b**q, "shell counting")
        check(all(x==y for x in S for y in S if (x+y)%2 == 0 and (x+y)//2 in S),
              "no arithmetic progression")
        # Three local tables. Their natural join must contain only equal output labels.
        triples = [(i,i+s,i+2*s) for i in range(1,L+1) for s in sorted(S)]
        for count in (1, len(triples)//2, len(triples)):
            A, C, Btab = {}, {}, defaultdict(list)
            for label,(i,j,k) in enumerate(triples[:count]):
                check(1 <= i < j < k <= 3*L, "wire range")
                A[i,j] = label
                Btab[j].append((k,label))
                C[i,k] = label
            joined = Counter((a,bv,C[i,k]) for (i,j),a in A.items()
                             for k,bv in Btab[j] if (i,k) in C)
            check(joined == Counter((z,z,z) for z in range(count)), "local diagonal extraction")
            trials += 1
    return trials


def gross(u,v):
    return (u+v)*(3+v-u)**2/18


def operating(x,y):
    """Own profit in actual locations, allowing crossing and co-location. t=1, c=0."""
    if x == y: return x-y
    a = 2+x+y if x < y else 4-x-y
    return abs(y-x)*a*a/18


def profile(z):
    a = min(.5, max(0., .75-1.5*z))
    b = min(.5, max(0., (13-math.sqrt(64+216*z))/6))
    delta0 = gross(b,.5)-.5+z*(.5-b)
    delta1 = gross(a,a)-gross(.5,b)+z*(.5-a)
    return a,b,delta0,delta1


def demand(x,y,p,q):
    if x==y:
        return 1 if p < q else 0 if p > q else B
    h=(x+y)/2+(q-p)/(2*(y-x))
    return min(1,max(0,h if x<y else 1-h))


def check_prices():
    """Rational arithmetic, including outflanking, ties and full-market deviations."""
    grid = [Q(i,12) for i in range(13)]
    trials = 0
    for x,y in it.product(grid,repeat=2):
        p = abs(x-y)*(2+x+y if x<y else 4-x-y)/3
        q = 2*abs(x-y)-p
        profit = operating(x,y)
        check(p*demand(x,y,p,q) == profit, "equilibrium revenue")
        for alt in [Q(i,40) for i in range(81)] + [p]:
            check(alt*demand(x,y,alt,q) <= profit, "price deviation")
            trials += 1
    return trials

def check_locations():
    """Optimize against each continuation in the full interval, labels fixed in each trial."""
    replies = 0
    zgrid = [i/120 for i in range(91)] + [35/72, 0.5-ROOT/3]
    for z in zgrid:
        a,b,_,_ = profile(z)
        for u,v,r in [(a,a,z),(b,.5,z),(.5,b,0.),(.5,.5,0.)]:
            for sign in (-1,1):
                x,y = .5+sign*u, .5-sign*v
                obj = operating(x,y)-r*abs(x-.5)
                for alt in [i/500 for i in range(501)]+[x,y]:
                    check(operating(alt,y)-r*abs(alt-.5) <= obj+TOL,"location deviation")
                    replies += 1
    return replies


def check_technology():
    """Stress-test adoption, resource costs, exit and consumer surplus."""
    n = 0
    rng = random.Random(12076)
    grid = [(i/1200,)*3 for i in range(1,1001)]
    grid += [(rng.random(),rng.random(),rng.random()) for _ in range(12000)]
    trial = .5-ROOT/3
    grid += [(trial,)*3,(1/6,)*3,(35/72,)*3,(.5,)*3]
    for prices in grid:
        _,M,P,z = metric(prices)
        a,b,gain0,gain1 = profile(z)
        D = 2*a
        r = gross(a,a)-M-z*a
        h = gross(b,.5)-M-z*b
        k = gross(.5,b)-P
        f = .5-P
        check(near(h-f,gain0) and near(r-k,gain1),"profit gains")
        check(near(r-f,(1-D)*(z-1)/2),"profit change")
        check(0 <= b <= a+TOL <= .5+TOL, "strategic substitution")
        if D < 1-1e-6:
            check(gain0>0 and gain1>0, "strict choice over dedicated")
            if r >= -TOL:
                check(f>r and gain1>gain0 and D>=ROOT-TOL, "viable trap")
        else:
            check(near(gain0,0) and near(gain1,0), "endpoint indifference")
        if r>=-TOL: check(D>=ROOT-TOL,"entry bound")
        if near(z,trial) and near(M,trial): check(near(D,ROOT) and near(r,0),"sharp entry bound")
        # Integrate the quadratic travel loss via an antiderivative on the left half.
        L = (1-D)/2
        travel = 2*((.5-L)**3+L**3)/3
        cs = 1-D+1/12-travel
        check(near(cs,(1-D)*(1+D/4)), "consumer gain")
        check(near(cs+2*(r-f),(1-D)*(z+D/4)), "total gain")
        n += 1
    return n


def check_finite_grid():
    """Optimize exactly over small location grids for the LIMIT cost functions only."""
    tests=0
    for n in [2,4,8]:
        xs = [Q(i,2*n) for i in range(2*n+1)]
        for z in [Q(0),Q(1,6),Q(1,5),Q(1,4),Q(1,3),Q(35,72),Q(1,2),Q(2,3)]:
            a,b,_,_ = profile(float(z))
            for r,t,u,v in [(z,z,a,a),(z,0,b,.5),(0,z,.5,b),(0,0,.5,.5)]:
                def br(y,rate):
                    values = [operating(x,y)-rate*abs(x-B) for x in xs]
                    best = max(values)
                    return {x for x,value in zip(xs,values) if value == best}
                R = {y:br(y,r) for y in xs}
                S = {x:br(x,t) for x in xs}
                pure = [(x,y) for x in xs for y in xs if x in R[y] and y in S[x]]
                for x,y in pure:
                    error=max(abs(float(abs(x-B))-u),abs(float(abs(y-B))-v))
                    check(error <= 1/(2*n)+TOL, "grid distance diagnostic")
                    tests += 1
    return tests



def check_entry_regions():
    """Exact integer sweep. One step is 1/120, so all profit extrema occur on-grid.

    For the two fixed prices i/N <= j/N vary k/N from 1/N beyond i/N+j/N.
    Geodesic closure, profits and monotonicity are all evaluated independently
    of the closed-form test in Theorem 3. Count an open hiatus only for strictly
    negative intervening profit. Do not turn a zero at an isolated point into exit.
    """
    N = 120
    triples = 0
    pairs = 0
    gaps = 0
    for i in range(1,N+1):
        for j in range(i,N+1):
            initial_positive = gap = second_positive = last_negative = False
            previous_m = previous_2p = -1
            for k in range(1,2*N+2):
                x,y,w = min(i,j+k),min(j,i+k),min(k,i+j)
                M = max(x,y,w)
                twice_p = x+y+w
                g = twice_p-2*M
                check(g == max(0,i-abs(k-j)), "triangular slope")
                check(M >= previous_m and twice_p >= previous_2p, "nondecreasing price at any design")
                previous_m,previous_2p = M,twice_p
                d = min(2*N,max(0,3*N-6*g))
                profit = d*(N-g) - 4*N*M   # profit scaled by 4N^2
                if profit > 0:
                    check(not last_negative,"no third profitable window")
                    initial_positive = True
                    if gap: second_positive = True
                elif profit < 0:
                    if initial_positive: gap = True
                    if second_positive: last_negative = True
                triples += 1
            test = (6*i>N and min(2*N,max(0,3*N-6*i))*(N-i)<4*N*j
                    and 12*(i+j)<7*N)
            check(test == second_positive,"if and only if condition")
            if test:
                gaps += 1
                check(last_negative,"final loss of second entrant")
            pairs += 1
    check(pairs==N*(N+1)//2 and gaps>0,"tariff sweep")
    return triples,pairs,gaps


def sample_values(r,s=Q(1,4),h=Q(3,10)):
    _,M,P,g = metric((r,s,h))
    D = max(Q(0),min(Q(1),Q(3,2)-3*g))
    setup = M+g*D/2
    profit = D/2-setup
    count = "1 or 2" if profit==0 else "2" if profit>0 else "1"
    return (r,s,h,M,g,D,setup,profit,B-P,count)


def entry_roots(s=.25,h=.30):
    S=s+h
    return (h-s+(9-math.sqrt(9+96*h))/12,
            S-(5-math.sqrt(96*S-47))/12,
            1-S)


def check_table():
    # Tuple order after s,h: M, g, D, K_R, pi_R, pi_F, active count.
    expected = (
        (".25",".30",".20",".90",".39000",".06000",".100","2"),
        (".30",".30",".25",".75",".39375","-.01875",".075","1"),
        (".35",".35",".20",".90",".44000",".01000",".050","2"),
        (".46",".46",".09","1",".50500","-.00500","-.005","1")
    )
    for target in expected:
        row=sample_values(Q(target[0]))
        check(row[3:-1]==tuple(map(Q,target[1:-1])) and row[-1]==target[-1],"Table 1")
    r0,r1=sample_values(Q(".30")),sample_values(Q(".35"))
    check(r1[6]-r0[6]==Q(".04625") and (r1[5]-r0[5])/2==Q(".075"),"recovery accounting")
    for n,r in enumerate(entry_roots()):
        check(abs(sample_values(Q.from_float(r))[-3])<Q(1,10**12),"zero profit")
        check((sample_values(Q.from_float(r-1e-7))[-3]>0)==(n%2==0),"left limit")
        check((sample_values(Q.from_float(r+1e-7))[-3]>0)==(n%2==1),"right limit")
    a,b,gain0,gain1=profile(.25)
    check(near(gain0,.00607412446586) and near(gain1,.0182045584306),"fee thresholds")
    check(gain0<.01<gain1 and near(a-.25*(1+a)-.01,.02125),"two adoption equilibria")
    return len(expected)



def discount_cases():
    """Input tariffs, expected M, g, D, setup, profit, entrant count in Table 2."""
    return [
        ("Initial",(".25",".30",".35"),(".35",".20",".90",".44000",".01000"),2),
        ("A",(".25",".30",".32"),(".32",".23",".81",".41315","-.00815"),1),
        ("B",(".22",".30",".35"),(".35",".17",".99",".43415",".06085"),2),
        ("A less 1%",(".2475",".297",".3168"),
         (".3168",".2277",".8169",".409804065","-.001354065"),1),
    ]


def decision_cases(M,P,g):
    """Enumerate the nine initial strategy profiles using numerical best replies.

    Independent of the sign-of-profit test: solve the continuation marginal
    conditions by bisection, then compare all entry/contract deviations.
    """
    M,P,g=map(float,(M,P,g))
    def marginal(u,v):
        return (3+v-u)*(3-3*u-v)/18
    def optimum(v):
        lo,hi=0.,.5
        for _ in range(65):
            mid=(lo+hi)/2
            if marginal(mid, mid if v is None else v)>g:
                lo=mid
            else:
                hi=mid
        return (hi+lo)/2
    a,b=optimum(None),optimum(.5)
    def payoff(own,other):
        if own=="Out": return 0.
        if other=="Out": return 2-(M if own=="R" else P)
        if own=="F": return gross(.5,b if other=="R" else .5)-P
        u,v=(a,a) if other=="R" else (b,.5)
        return gross(u,v)-M-g*u
    choices=["Out","F","R"]
    for i,j in it.product(choices,repeat=2):
        first,second=payoff(i,j),payoff(j,i)
        deviation=max(max(payoff(k,j)-first,payoff(k,i)-second) for k in choices)
        yield i,j,first,second,deviation,deviation<=TOL


def discount_rows():
    for label,charges,expected,count in discount_cases():
        fees=tuple(map(Q,charges))
        d,M,P,g=metric(fees)
        D=min(Q(1),max(Q(0),Q(3,2)-3*g))
        setup=M+g*D/2
        profit=D/2-setup
        check((M,g,D,setup,profit)==tuple(map(Q,expected)),"discount calculations")
        check(d==fees,"discount tariffs must be metric")
        decisions=list(decision_cases(M,P,g))
        active={int(i!="Out")+int(j!="Out") for i,j,_,_,_,eq in decisions if eq}
        check(active=={count},"entry by exhaustive first-stage deviations")
        rr=next(pay for i,j,pay,_,_,_ in decisions if i==j=="R")
        check(near(rr,float(profit)),"bisection versus closed form")
        yield label,*fees,M,P,g,D,D/2,setup,profit,count


def check_discounts():
    start,A,second,strict=list(discount_rows())
    check(start[3]-A[3]==start[1]-second[1]==Q(".03"),"equal discounts")
    check(A[5]==second[5]==Q(".435"),"fixed half-perimeter")
    check(second[9]-A[9]==Q(".021") and second[8]-A[8]==Q(".09"),"revenue versus setup")
    check(all(x==Q(".99")*y for x,y in zip(strict[1:4],A[1:4])),"scale all three quotes")
    # Costs are affine in u. Compare both endpoints exactly, including the
    # dedicated cost which equals the pooled endpoint cost.
    for u in (Q(0),B):
        cA=A[4]+A[6]*u
        cB=second[4]+second[6]*u
        c2=strict[4]+strict[6]*u
        check(cA-cB == Q("-.03")+Q(".06")*u <= 0,"cost dominance")
        check(c2<cB,"strict cost dominance")
    zc=(7-math.sqrt(96*.435-23))/12
    check(float(second[6])<zc<float(A[6]),"threshold straddled")
    d,M,P,z=metric([Q(1,4)]*3)
    D=Q(3,2)-3*z
    K=M+z*D/2
    rr,ff=D/2-K,B-P
    check((P-K)/P==Q(1,12) and (ff-rr)/ff==Q(3,4),"firm savings and profit loss")
    return len(discount_cases())*9


def check_schedules():
    """Sweep all feasible cost slopes on an integer grid at fixed rho.

    rho=q/m, z=2i/(3m), t=1. Tariffs are in units 1/(6m). All integer
    products give exact signs, including the endpoints and the zero case.
    """
    m=1200
    scale=6*m
    trials,bands,levels,equalities=0,0,0,0
    for q in range(1,3*m//4+1):
        positive,negative=False,False
        prevM=prevprofit=None
        for i in range(q+1):
            # Triangle with the required longest side and two equal sides.
            x,y,w=6*q-2*i,3*q+i,3*q+i
            d=(min(x,y+w),min(y,x+w),min(w,x+y))
            M=max(d)
            g=sum(d)-2*M
            check(sum(d)==12*q and g==4*i and d==(x,y,w),"realizable price vector")
            D=min(2*scale,max(0,3*scale-6*g))
            profit=D*(scale-g)-4*scale*M  # 4*scale^2 times normalized profit
            if i:
                check(M<prevM,"lower central bill at fixed endpoint bill")
                if 2*q<m:
                    check(profit<=prevprofit,"profit nonincreasing when profitable schedules possible")
                    if 6*g>scale: check(profit<prevprofit,"strict decline on interior branch")
            if 2*q<m and (8*q*q-26*q*m+9*m*m)<0:
                # Compare with z_c without taking the square root.
                discr=(7*m-8*i)**2-(96*q-23*m)*m
                check((profit>0)==(discr>0) and (profit<0)==(discr<0),"critical slope")
                if profit==0: equalities+=1
            elif 2*q>=m:
                check(profit<=0,"no positive schedules above upper threshold")
            else:
                check(profit>=0,"no loss below lower threshold")
            positive |= profit>0
            negative |= profit<0
            prevM,prevprofit=M,profit
            trials+=1
        window=2*q<m and 8*q*q-26*q*m+9*m*m<0
        check(window==(positive and negative),"opposite signs iff inside window")
        bands+=int(window)
        levels+=1
    check(equalities>0,"sampled exact break-even")
    rho_star=(13-math.sqrt(97))/8
    check(near(2*rho_star/3,.5-ROOT/3),"threshold equals equilateral extremum")
    return trials,bands,levels,equalities


def write_tables(folder):
    def fmt(x):
        return x if isinstance(x,str) else f"{float(x):.12g}"
    header=["r","s","h","M","g","D","pooled_setup","pooled_profit","dedicated_profit","entrants"]
    for name,values in (("table1.csv",[250,300,350,460]),("entry_curve.csv",range(220,501))):
        with (folder/name).open("w",newline="",encoding="utf-8") as f:
            w=csv.writer(f,lineterminator="\n")
            w.writerow(header)
            for k in values:
                w.writerow(list(map(fmt,sample_values(Q(k,1000)))))
    with (folder/"fee_example.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(["own","rival","revenue","setup","fee","own_net_profit"])
        z=.25
        a,b,_,_=profile(z)
        for own,rival,u,v in [('F','F',.5,.5),('R','F',b,.5),('F','R',.5,b),('R','R',a,a)]:
            revenue = gross(u,v)
            cost = .25+z*u if own=='R' else .375
            fee = .01 if own=='R' else 0.
            w.writerow(list(map(fmt,[own,rival,revenue,cost,fee,revenue-cost-fee])))

    def save(name,header,rows):
        with (folder/name).open('w',newline='',encoding='utf-8') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow(header)
            for line in rows:
                w.writerow([fmt(value) for value in line])

    rows=list(discount_rows())
    save("table2.csv",["schedule","AB","AC","BC","M","P","g","D","revenue",
                      "pooled_setup","pooled_profit","entrants"],rows)
    save("contract_choices.csv",["schedule","firm_1","firm_2","profit_1","profit_2",
          "best_unilateral_gain","pure_equilibrium"],
          ((row[0],*pair) for row in rows for pair in decision_cases(*row[4:7])))
    save("figure_cost.csv",["radius","schedule_A","schedule_B","A_minus_B"],
         ((u,Q(".32")+Q(".23")*u,Q(".35")+Q(".17")*u,Q("-.03")+Q(".06")*u)
          for u in (Q(i,200) for i in range(101))))
    def profit_line():
        zc=(7-math.sqrt(96*.435-23))/12
        for z in sorted([i/1000 for i in range(150,291)]+[1/6,zc]):
            D=min(1,max(0,1.5-3*z))
            profit=(1-z)*D/2-(.435-z/2)
            yield z,D,(0.0 if abs(profit)<1e-12 else profit)
    save("figure_profit.csv",["z","D","pooled_profit_at_rho_0.435"],profit_line())


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path)
    args=cli.parse_args()
    lines = []
    checks = [
        ("raw service designs",check_workloads),
        ("AP-free diagonal extractions",check_triangle),
        ("weighted cuts",check_geometry),
        ("unilateral price checks",check_prices),
        ("unilateral location checks",check_locations),
        ("technology and welfare cases",check_technology),
        ("pure grid profiles inspected",check_finite_grid),
        ("rows of Table 1 and associated calculations",check_table),
        ("entry and contract profiles in the discount comparison",check_discounts),
    ]
    for label, fn in checks:
        lines.append(f"PASS   {fn():>8,}   {label}")
    size,bands,levels,zeros=check_schedules()
    lines += [f"PASS   {size:>8,}   fixed-total schedules across {levels} half-perimeters",
              f"PASS   {bands:>8,}   half-perimeters with opposite profit signs",
              f"PASS   {zeros:>8,}   exact break-even schedules in that window"]
    triples,pairs,gaps = check_entry_regions()
    lines += [f"PASS   {triples:>8,}   tariff triples (exact integer arithmetic)",
              f"PASS   {pairs:>8,}   pairs of fixed charges, including {gaps} with an open hiatus",
              "",
              "Break-even tariffs in Table 1 = " + ", ".join(f"{r:.12f}" for r in entry_roots()),
              f"Sharp distance bound = {ROOT:.12f}",
              f"Equilateral g/t at the bound = {.5-ROOT/3:.12f}",
              f"Half-perimeter threshold rho_* = {(13-math.sqrt(97))/8:.12f}",
              f"Critical z at rho = 0.435 is {(7-math.sqrt(96*.435-23))/12:.12f}",
              "No outside data. These checks do not replace the analytic proofs."]
    report="\n".join(lines)+"\n"
    print(report,end="")
    if args.output:
        args.output.mkdir(exist_ok=True,parents=True)
        (args.output/"checks.txt").write_text(report,encoding="utf-8")
        write_tables(args.output)


if __name__ == "__main__":
    main()
