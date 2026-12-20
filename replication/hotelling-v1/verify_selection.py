"""Independent checks for entry timing, discount rankings and capacity bounds.

Python 3.10+, standard library only. Pure price/location continuations, t = 1.
An action string names the row firm's action first. O means exit.
"""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import isclose, log2, sqrt
from pathlib import Path

ACTIONS = "OFR"
TOL = 1e-10
V = 9/4


def close(x, y):
    assert isclose(x, y, rel_tol=1e-10, abs_tol=2e-12), (x, y)


def geometry(prices):
    # Compute the three distances directly, without using the path formula.
    d = [min(x, sum(prices)-x) for x in prices]
    M, P = max(d), sum(d)/2
    return M, 2*(P-M)


def operating(u, v):
    # Compute the left firm's revenue from prices and marginal customer.
    x, y = .5-u, .5+v
    if u+v == 0:
        return 0.
    px, py = (y-x)*(2+x+y)/3, (y-x)*(4-x-y)/3
    share = (x+y)/2+(py-px)/(2*(y-x))
    return share*px


def game(M, g):
    # Pooled vs dedicated optimum from the first order condition by bisection.
    P = M+g/2
    D = min(1., max(0., 1.5-3*g))
    a = D/2
    lo, hi = 0., .5
    for _ in range(55):
        u = (lo+hi)/2
        if (3.5-u)*(2.5-3*u)/18 > g:
            lo = u
        else:
            hi = u
    b = (lo+hi)/2
    pay = dict(OO=0., OF=0., OR=0., FO=2-P, RO=2-M,
               RF=operating(b,.5)-M-g*b, FR=operating(.5,b)-P,
               FF=.5-P, RR=operating(a,a)-M-g*a)
    close(pay['RR'], (1-g)*D/2-M)
    for j in ACTIONS:
        assert pay['R'+j]+TOL >= pay['F'+j]
    assert pay['RF']+TOL >= pay['RR']
    return pay, D


def outcomes(pay):
    # Enumerate best responses for all three actions, then all follower plans.
    br = {j: [i for i in ACTIONS if pay[i+j] >=
              max(pay[h+j] for h in ACTIONS)-TOL] for j in ACTIONS}
    simultaneous = {a+b for a,b in product(ACTIONS,repeat=2)
                    if a in br[b] and b in br[a]}
    sequential = set()
    for plan in product(*(br[j] for j in ACTIONS)):
        moves = [a+b for a,b in zip(ACTIONS,plan)]
        best = max(pay[h] for h in moves)
        sequential.update(h for h in moves if pay[h] >= best-TOL)
    return simultaneous, sequential


def symmetric_mix(pay):
    m, pi = pay['RO'], pay['RR']
    assert m > 0 and pi < 0
    p = m/(m-pi)
    expected = {i: (1-p)*pay[i+'O']+p*pay[i+'R'] for i in ACTIONS}
    close(expected['R'], 0.)
    assert expected['F'] <= TOL and 0 < p < 1
    close((1-p)**2+2*p*(1-p)+p*p, 1)
    return p, expected['F']


def buyer_and_total(M, g, D, p, value=V):
    # Integrate squared distance directly over each supplier's half market.
    half = .5
    x = (1-D)/2
    travel = 2*(x**3+(half-x)**3)/3
    c1, w1 = value-(value-.25)-1/12, value-M-1/12
    c2, w2 = value-D-travel, value-travel-2*(M+g*D/2)
    close(c2, value-1/12-3*D/4-D**2/4)
    close(w2, c2+2*((1-g)*D/2-M))
    ec = p*p*c2+2*p*(1-p)*c1
    ew = p*p*w2+2*p*(1-p)*w1
    return c1,w1,c2,w2,ec,ew


def examples():
    rows = []
    for label,prices in [('row1',(.25,.30,.25)),('row2',(.25,.30,.30)),
                         ('row3',(.25,.30,.35)),('row4',(.25,.30,.46)),
                         ('A',(.25,.30,.32)),('B',(.22,.30,.35))]:
        M,g = geometry(prices)
        pay,D = game(M,g)
        pure,seq = outcomes(pay)
        mix = pay['RR'] < 0
        p,dev = symmetric_mix(pay) if mix else (1.,pay['FR'])
        c1,w1,c2,w2,ec,ew = buyer_and_total(M,g,D,p)
        cp,wp = (c1,w1) if mix else (c2,w2)
        if mix:
            close(ec,ew)
        if label == 'row2':
            close(p, float(Q(272,275)))
            close(dev, -.019369599611310073)
            close(p*p, float(Q(73984,75625)))
        if label == 'A':
            close(p, float(Q(33600,33763)))
            close(ec, 1.3833048250096358)
            close(w1, 1.8466666666666667)
        if label == 'B':
            close(c2, 1.1791416666666667)
            close(w2, 1.3008416666666666)
        rows.append([label,*prices,M,g,D,pay['RO'],pay['RR'],
                     '|'.join(sorted(pure)),'|'.join(sorted(seq)),
                     p,(1-p)**2,2*p*(1-p),p*p,2*p,dev,cp,wp,ec,ew])
    return rows


def test_entry_games():
    cases = 0
    for i in range(1,121):
        M = i/100
        for j in range(i+1):
            g = j/100
            pay,D = game(M,g)
            # Numerical indifference at a tie is covered separately below.
            if abs(pay['RR']) < 1e-8:
                continue
            pure,seq = outcomes(pay)
            count = 2 if pay['RR'] > 0 else 1
            assert pure and seq and all(2-s.count("O")==count for s in pure|seq)
            if count == 1:
                assert all(s[1]=='O' for s in seq)
                p,dev = symmetric_mix(pay)
                if D < 1:
                    assert dev < 0
            cases += 1
    # On the knife-edge one player can enter for sure at any rival probability.
    pay,_ = game(.28125,.25)
    close(pay['RR'],0)
    for i in range(101):
        q = i/100
        assert (1-q)*pay['RO']+q*pay['RR'] >= -TOL
        assert pay['FR'] < 0
    return cases

def test_gap():
    # Scan only the loss interval between two profitable ranges.
    def J(g):
        return (1-g)*min(1.,max(0.,1.5-3*g))/2
    count = pairs = 0
    assert (Q(7,4)-Q(7,24))/(Q(7,4)-Q(85,384)) == Q(560,587)
    infimum = Q(656,683)
    assert (2-Q(7,24))/(2-Q(85,384)) == infimum
    for a in range(41,70):
        s = a/240
        for b in range(a,140-a):
            h = b/240
            if h-J(s) < TOL:
                continue
            pairs += 1
            S = s+h
            ph = (2-h)/(2-J(s))
            assert ph > infimum
            for i in range(161):
                r = h+(s-1/6)*(i-80)/80
                M,g = geometry((s,h,r))
                pi = J(g)-M
                if pi >= -TOL:
                    continue
                p = (2-M)/(2-M-pi)
                assert p+TOL >= ph and g > 1/6 and M+g <= S+TOL
                if i == 80:
                    close(p,ph)
                p_low = (1.75-M)/(1.75-J(g))
                assert p > p_low > Q(560,587)
                count += 1
    seq = []
    for j in range(2,11):
        s = Q(7,24)-Q(1,10**j)
        js = (1-s)*(Q(3,2)-3*s)/2
        assert Q(1,6)<s and js < s and 2*s<Q(7,12)
        seq.append((2-s)/(2-js))
    assert all(x>y for x,y in zip(seq,seq[1:]+[infimum]))
    assert seq[-1]-infimum < Q(1,10**9)
    return pairs,count


def test_discounts(value):
    lo = (13-sqrt(97))/8
    count = 0
    for i in range(1,101):
        rho = lo+(.5-lo)*i/101
        zc = (7-sqrt(96*rho-23))/12
        Dc = 1.5-3*zc
        at_cutoff = buyer_and_total(rho-zc/2,zc,Dc,1,value)
        close(at_cutoff[2],at_cutoff[3])
        # Extremise separately over both sides to cover every A/B pairing.
        high,low = [],[]
        for j in range(1,101):
            za = zc+(2*rho/3-zc)*j/100
            zb = zc*(1-j/100)
            for z,side in [(za, high),(zb,low)]:
                M = rho-z/2
                sides = (M,rho-M/2,rho-M/2)
                mg = geometry(sides)
                close(M,mg[0])
                close(z,mg[1])
                pay,D = game(M,z)
                pay["RO"] += value-V
                pay["FO"] += value-V
                if side is high:
                    assert pay['RR'] < 0
                    p,_ = symmetric_mix(pay)
                    assert 1-p <= 5*(z-zc)/(4*(value-2/3))+TOL
                else:
                    assert pay['RR'] > 0
                    p = 1
                row = buyer_and_total(M,z,D,p,value)
                if side is high:
                    close(row[4],row[5])
                    assert row[4] > at_cutoff[2]
                    assert row[2]-at_cutoff[2] > 3*(z-zc)
                side.append(row)
        assert max(u[0] for u in high) < min(v[2] for v in low)
        assert min(u[1] for u in high) > max(v[3] for v in low)
        assert min(u[4] for u in high) > max(v[2] for v in low)
        assert min(u[5] for u in high) > max(v[3] for v in low)
        count += len(high)*len(low)
    return count


def test_margins():
    # Exact corners of a bilinear expression and the product bound.
    vals = [(1-a)*d+a/2 for a,d in product([Q(0),Q(1,2)],[Q(0),Q(1,3)])]
    assert max(vals)==Q(5,12) and max(vals)>Q(3,8)
    lower = (3-max(vals))*(3-3*max(vals))
    assert lower == Q(217,48) and lower/18-Q(1,4)==Q(1,864)
    checks = 0
    for ai in range(51):
        alpha = ai/100
        for di in range(1,61):
            d = di/180
            for ui in range(di+1):
                u,v = ui/180,(di-ui)/180
                # Derive H by differentiating (2L+T)^2/(18L).
                T = d*(1+v-u)+alpha*(v*(.5-v)-u*(.5-u))
                Tu = (1-2*u)-alpha*(.5-2*u)
                h18 = 2*(2*d+T)*(2+Tu)/d-(2*d+T)**2/d**2
                assert h18 >= float(lower)-TOL
                checks += 1
    return checks


def test_finite_bound():
    n, q, b, L = 1024,1024,1,4
    eps, P, M = .001,.425,.30
    eta = log2(1+3*sqrt(5)*eps)+b/(b+q)
    delta = P*(1+log2(L)+(3*n*eta+log2(3))/(1-eta))/n
    limit = M+(P-M)*768/n
    close(limit,.39375)
    assert 0<eta<1 and delta<.01560 and limit-delta>.37815>operating(.375,.375)
    # A tighter projection-specific lower bound must also imply the quoted one.
    e = log2(1+6*eps)+b/(b+q)
    direct = (768*P+M*log2(2**256-1)-P*log2(L)-
              (3*n*M*e+P*log2(3))/(1-e))/n
    assert direct > limit-delta
    return eta,delta,limit-delta

def audit_inputs():
    records = list(product((0,1), repeat=2))
    def accepted(triple, rule, extra):
        block = [tuple(x[i] for i,s in enumerate(rule) if s==0) for x in triple]
        for (a,b,c),s in zip(zip(*triple),rule):
            if s == -1 and not (a==b==c):
                return False
            if s == 1 and not (a==b==1-c):
                return False
        if extra and block[0]==block[1]==block[2]:
            return True
        return any(not any(block[i]) and block[(i+1)%3]==block[(i+2)%3]
                   for i in range(3))
    rows = []
    for rule,ext in [((0,0),False),((-1,1),False),((0,0),True),
                     ((-1,0),False),((0,1),False)]:
        count = sum(accepted(triple,rule,ext) for triple in product(records,repeat=3))
        z = [(s+1)/2 for s in rule]
        x = sum(z)/2
        variance = sum((u-x)**2 for u in z)/2
        rows.append([*rule,int(ext),count,x,variance])
    assert [v[3] for v in rows]==[10,4,13,8,8]
    assert [v[4] for v in rows]==[.5,.5,.5,.25,.75]
    assert [v[5] for v in rows]==[0,.25,0,.0625,.0625]
    theta = .75
    t = 1/((theta-rows[3][4])**2-(theta-rows[4][4])**2)
    alpha = .10/t/(rows[1][5]-rows[0][5])
    close(t,4)
    close(alpha,.1)
    for passes,pool in [([(8,0,0),(0,8,0)],8), ([(8,8,0)],16)]:
        assert sum(map(max,zip(*passes)))==16
        assert max(map(sum,passes))==pool
    return rows


def export(filename, header, rows):
    with filename.open('w',encoding='utf-8',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(header.split())
        for row in rows:
            writer.writerow([f'{v:.12f}' if isinstance(v,float) else v for v in row])


def main():
    if not __debug__:
        raise SystemExit("Run without -O so that checks are active.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    params = parser.parse_args()
    rows = examples()
    cases = test_entry_games()
    pairs,nodes = test_gap()
    values = (2., 2.25, 3., 10.)
    rankings = sum(test_discounts(value) for value in values)
    margins = test_margins()
    eta,delta,bill = test_finite_bound()
    audit = audit_inputs()
    report = [
        'Entry selection, surplus and auxiliary checks',
        'Pure location and price continuations. No pooling or entry fee. t=1.',
        f'PASS  All 3x3 simultaneous profiles and all sequential follower plans in {cases} games off break-even.',
        f'PASS  {pairs} tariff pairs and {nodes} interior loss nodes, with a rational sequence approaching the sharp bound.',
        f'Joint entry probability infimum (656/683)^2 = {(656/683)**2:.12f}.',
        f'With abstention and V >= 2: (560/587)^2 = {(560/587)**2:.12f}.',
        f'At r=.30: p={272/275:.12f}, both={(272/275)**2:.12f}, expected number={544/275:.12f}.',
        f'PASS  Consumer and total surplus rankings for {rankings} comparisons at V = {values}.',
        f'PASS  Small-distance bound 5/12 and 18 H >= 217/48 by exact arithmetic, plus {margins} derivative checks.',
        f'PASS  Finite allowance eta={eta:.12f}, Delta={delta:.12f}, lower bill={bill:.12f}.',
        'PASS  Synthetic two-field pilot with 64 inputs per rule, two quotes and two indifference prices.',
        'The checks do not prove the theorems, validate the external arithmetic estimate or provide market data.'
    ]
    print('\n'.join(report))
    if params.output:
        dst=params.output
        dst.mkdir(exist_ok=True,parents=True)
        export(dst/'selection.csv',
               'case s h r M g D profit_solo profit_joint simultaneous_pure sequential_pure '
               'p_symmetric P_none P_single P_both E_count payoff_F_vs_symmetric '
               'CS_pure W_pure CS_symmetric W_symmetric',rows)
        export(dst/'pilot.csv','s1 s2 extra_diagonal accepted_out_of_64 x variance',audit)
        (dst/'selection_checks.txt').write_text('\n'.join(report)+'\n',encoding='utf-8',newline='\n')


if __name__=='__main__':
    main()
