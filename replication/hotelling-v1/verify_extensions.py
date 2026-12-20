"""Checks for the entry model with individual losses, unequal weights and fees.
Use Python 3.10 or later. Run python verify_extensions.py [--output DIRECTORY].
All monetary parameters use t = 1. Numerical checks complement the proofs.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from math import isclose, sqrt
import argparse, csv

def check(x, message):
    if not x:
        raise AssertionError(message)

def near(x,y,eps=2e-10):
    check(isclose(float(x),float(y),abs_tol=eps,rel_tol=eps),(x,y))

def q(d,l):
    return d*(1-l+l*d)

def qp(d,l):
    return 1-l+2*l*d

def sep(g,a=0,l=0):
    # D iff R,R. This form also works in exact fractions.
    return max(0,min(1,(3-a-6*(1-l)*g)/(2*(1-a)+12*l*g)))

def J(g,a=0,l=0):
    d=sep(g,a,l)
    return (d-g*q(d,l))/2

def geom(s,h,r):
    # independent shortest paths for the 3 raw links
    d=(min(s,h+r), min(h,s+r), min(r,h+s))
    m=max(d)
    return m, sum(d)-2*m

def profit(s,h,r,a=0,l=0,k=0):
    m,g=geom(s,h,r)
    return J(g,a,l)-m-k

def rev(u,v,a=0):
    if u+v==0:
        return 0.
    B=3+(v-u)*(1-a+a/(2*(u+v)))
    return (u+v)*B*B/18

def H(u,v,a):
    if u+v==0:
        return (3-a/2)**2/18
    c,e=1-a,a/2
    return (3+c*(v-u)+e*(v-u)/(u+v))*(3-c*(3*u+v)-e*(u+3*v)/(u+v))/18

def root(fun,lo,hi):
    if abs(fun(lo))<1e-14:
        return lo
    if abs(fun(hi))<1e-14:
        return hi
    check(fun(lo)*fun(hi)<0,(lo,hi,fun(lo),fun(hi)))
    for _ in range(62):
        m=.5*(lo+hi)
        if fun(m)*fun(lo)>0:
            lo=m
        else:
            hi=m
    return (lo+hi)/2

def radius_vs_F(g,a,l):
    h=lambda u: H(u,.5,a)-g*qp(2*u,l)
    if h(.5)>=0:
        return .5
    if h(0)<=0:
        return 0.
    return root(h,0.,.5)

def game(m,g,a=0,l=0,k=0,fee=0):
    """Payoff to first player as a function of its and the opponent's choice."""
    b=radius_vs_F(g,a,l)
    p=m+g/2
    U={('O',i):0 for i in "OFR"}
    U['R','O']=2-m-k-fee
    U['F','O']=2-p-k
    U['R','R']=J(g,a,l)-m-k-fee
    U['R','F']=rev(b,.5,a)-m-g*q(2*b,l)/2-k-fee
    U['F','R']=rev(.5,b,a)-p-k
    U['F','F']=.5-p-k
    def br(i,j):
        return U[i,j]>=max(U[x,j] for x in 'OFR')-1e-11
    return U,sorted({''.join(sorted((i,j))) for i,j in product('OFR',repeat=2) if br(i,j) and br(j,i)})

def pay_price(x,y,hx,hy):
    """Equilibrium prices and shares for the first firm, including quality differences.
    hx,hy are variance penalties in units of t. At identical locations net ties
    favour lower mismatch, then split equally. Orientation is by reflection.
    """
    if x>y:
        x,y=1-x,1-y
    L=y-x
    if L==0:
        return max(0,hy-hx),max(0,hx-hy),float(hx<hy)+.5*(hx==hy)
    W=L*(x+y)+hy-hx
    if W<=-2*L:
        return 0,-W,0
    if W>=4*L:
        return W-2*L,0,1
    return (2*L+W)/3,(4*L-W)/3,(2*L+W)/(6*L)

def quantity(x,y,hx,hy,p,r):
    if x==y:
        v=p+hx-r-hy
        if abs(v)<1e-12:
            return float(hx<hy)+.5*(hx==hy)
        return float(v<0)
    if x>y:
        x,y=1-x,1-y
    return max(0.,min(1.,(x+y)/2+(r-p+hy-hx)/(2*(y-x))))

def rawrev(x,y,hx,hy):
    p,_,share=pay_price(x,y,hx,hy)
    return p*share

def phi(x,a):
    u=abs(x-.5)
    return a*u*(.5-u)

def direct_deviations():
    # Includes strict inferior designs. Probe both sides of the demand kink.
    nprice=nloc=npricecases=0
    for a in [0.,.1,.3,.5]:
        for x,y in product([0.,.12,.43,.5,.51,.52,.8,1.],repeat=2):
            for extra1,extra2 in product([0.,1.],repeat=2):
                hx=phi(x,a)+extra1*a*(.25-abs(x-.5)/2)
                hy=phi(y,a)+extra2*a*(.25-abs(y-.5)/2)
                p,r,share=pay_price(x,y,hx,hy)
                near(share,quantity(x,y,hx,hy,p,r))
                near(p,pay_price(y,x,hy,hx)[1])
                check(0<=p<=2 and 0<=r<=2,'price bounds')
                kinks=[r+hy-hx+(y-z)**2-(x-z)**2 for z in (0,1)]
                tests=[j/50 for j in range(101)]+[k+d for k in kinks for d in (-1e-7,0,1e-7)]
                for pr in tests:
                    if 0<=pr<=2:
                        check(pr*quantity(x,y,hx,hy,pr,r)<=p*share+1e-9,(x,y,hx,hy,pr))
                        nprice+=1
                npricecases+=1
    for g,a,l in product([0.,.05,.1,.14,1/6,.17,.195,.2,.23,.25],
                         [0.,.02,163/2550,.1,1/6,.2,.4,.49,.5],
                         [0.,.1,.2,.4,.6,2/3,.8,.98]):
        z=sep(g,a,l)/2
        b=radius_vs_F(g,a,l)
        check(b<=z+1e-10,'best response order')
        for u,v,cost in [(z,z,g),(b,.5,g),(.5,b,0.),(.5,.5,0.)]:
            y=.5+v
            reference=rev(u,v,a)-cost*q(2*u,l)/2
            near(rawrev(.5-u,y,phi(.5-u,a),phi(y,a)),rev(u,v,a))
            for j in range(201):
                x=j/200
                w=abs(x-.5)
                # Cheapest and a dominated service with the same x. The lower
                # bound on active share is used even for deviations with high variance.
                for hx in (phi(x,a),a*(.25-w*w)):
                    value=rawrev(x,y,hx,phi(y,a))-cost*q(2*w,l)/2
                    check(value<=reference+1e-9,(x,g,a,l,u,v,cost,value,reference))
                    nloc+=1
    return npricecases,nprice,nloc

def minimum(s,a,l):
    # 12*L(D) = 6D+(3-a-2(1-a)D)(2-Q(D))/Q'(D)
    def value(d):
        return d/2+(3-a-2*(1-a)*d)*(2-q(d,l))/(12*qp(d,l))
    start=sep(s,a,l)
    lo,hi=start,1.
    for _ in range(70):
        x,y=(2*lo+hi)/3,(lo+2*hi)/3
        if value(x)<value(y):
            hi=y
        else:
            lo=x
    return min(value(start),value(1.),value((lo+hi)/2))

def cutoff(l):
    return 1/(12*(1+l))-F(1,20)

def distance_floor(l):
    return root(lambda d:2*l*d**3+(2+7*l)*d*d+(7-3*l)*d-6,0.,1.)

def arithmetic_checks():
    s,h=F(1,4),F(3,10)
    for r,value in zip([25,30,35,46],[6000,-1875,1000,-500]):
        check(profit(s,h,F(r,100))==F(value,100000),('table1',r))
    tA,tH=F(163,2550),F(1,6)
    check(J(F(23,100),tA)==F(32,100),'A discount break-even')
    check(profit(s,h,h,tH)==0,'hiatus closes at 1/6')
    for a in [F(0),F(1,10),F(1,6),F(1,5)]:
        check(J(F(15,100),a)-F(35,100)==F(3,40),'B at 0.05')
    check(profit(s,h,h,F(1,10))==F(-1,120),'A at 0.05')
    check(J(F(23,100),F(1,10))-F(32,100)==F(23,4500),'A at 0.03')
    check(J(F(17,100),F(1,10))-F(35,100)==F(13,200),'B at 0.03')
    check(J(F(99,400),F(1,10))-F(297,1000)<0,'strictly cheaper A')
    for l in (F(j,1000) for j in range(1000)):
        g=F(1,6)/(1+l)
        check(J(g,0,l)+g-(s+h)==cutoff(l),'re-entry margin')
        check(F(9,32)-J(s,0,l)==12*l*(5+5*l-3*l*l)/(32*(4+6*l)**2),'value at h')
        check((cutoff(l)>0)==(l<F(2,3)),'lambda threshold')
    for ix in range(501):
        a=F(ix,1000)
        check((profit(s,h,h,a)<0)==(a<tH),'hiatus sign')
        check((J(F(23,100),a)<F(32,100))==(a<tA),'A threshold')
    near(distance_floor(0),(sqrt(97)-7)/4)
    for j in range(100):
        l=j/100
        d=distance_floor(l)
        g=(.5-d/3)/qp(d,l)
        near(J(g,0,l),g)
        near(sep(g,0,l),d)
    # One more path with no final exit, verified in rational arithmetic.
    for r,sign in [(259,1),(299,-1),(359,1),(499,1)]:
        check(profit(F(24,100),F(259,1000),F(r,1000),0,F(4,5))*sign>0,'2/1/2')
    return tA,tH

def path_checks():
    # Independent grid calculation using the raw 3-link distances. Only classify
    # strict cases for which grid spacing is much smaller than the profit margin.
    n=matches=0
    for a,l,s in product([0.,.1,.2,.4,.5],[0.,.2,.4,.6,.8,.95],[.11,.18,.22,.24,.25]):
        e=(1+a)/(6*(1+l))
        m=minimum(s,a,l)
        for h,k in product([.25,.259,.28,.30,.32,.35,.41],[.0,.005,.018,.033,.06]):
            target=s+h+k
            if min(abs(target-m),abs(target-(.5+e/2)),abs(target-.5),abs(.5-s-k))<.00005:
                continue
            theory=s>e and m<target<.5+e/2
            prices=[h-s+2*s*i/2000 for i in range(2001)]+[0.,h,h+s,max(h,h+s-e)]
            pattern=[]
            for r in sorted(prices):
                v=profit(s,h,r,a,l,k)
                if abs(v)>1e-10 and (not pattern or pattern[-1]!=(v>0)):
                    pattern.append(v>0)
            observed=pattern[:3]==[True,False,True]
            check(theory==observed,(a,l,s,h,k,m,pattern,theory))
            if theory:
                check(pattern==([True,False,True]+([False] if target>.5 else [])),'tail')
            n+=1
            matches+=theory
    return n,matches

def designs():
    # Brute-force weighted designs on equal-count cells; overachievement is
    # allowed. Rounding the optimum up to the next cell costs at most 1/n.
    ndesign=0
    for n,l in product(range(1,9),[0.,.2,.6,.9]):
        def W(x):
            return 2*x/(sqrt((1-l)**2+4*l*x)+1-l)
        weights=[W((i+1)/n)-W(i/n) for i in range(n)]
        for ss in product((-1,0,1),repeat=n):
            d=abs(sum(x*y for x,y in zip(ss,weights)))
            k=sum(x!=0 for x in ss)
            check(q(d,l)<=k/n+1e-10,'capacity lower bound')
            check(W(k/n)+1e-10>=d,'top-weight selection')
            ndesign+=1
    for m in (1,2,3,4,8,16,32):
        t={(0,0,0)}
        for j in range(1,m):
            t.update([(0,j,j),(j,0,j),(j,j,0),(j,j,j)])
        check(len(t)==4*m-3,'entry count')
        if m>1:
            w={a for a in t if min(a)>0}
            check(w=={(j,j,j) for j in range(1,m)} and 5*len(w)>=len(t),'diagonal')
        for site in range(3):
            for j in range(m):
                col=(0,j)
                pivots={a[site] for a in t if a[:site]+a[site+1:]==col}
                check(pivots=={j},'private column')
    return ndesign

def fee_checks():
    u,eq=game(.3,.25)
    delta=u['R','F']-u['F','F']
    for f,expect in [(0,['OR']),(delta/2,['OR']),(delta,['FF','OR']),
                     (.01,['FF','OR']),(.125,['FF','OR']),(.1251,['FF'])]:
        check(game(.3,.25,fee=f)[1]==expect,('fee rule',f))
    for j in range(150):
        fee=delta*j/150
        for r,counts in [(.25,{2}),(.3,{1}),(.35,{2}),(.46,{1})]:
            choices=game(*geom(.25,.3,r),fee=fee)[1]
            check({2-c.count('O') for c in choices}==counts,'small fee')
    joint=[]
    for r in [.25,.30,.35,.40,.46]:
        joint.append(game(*geom(.25,.30,r),0,.20,.005,.001)[1])
    check(joint==[['RR'],['OR'],['OR'],['FF','RR'],['OR']],'joint example')
    # Check the contractual best replies independently of the formula for entry.
    count=0
    for a,l,g,m,k in product([0.,.1,.2,.4,.5],[0.,.2,.4,.6667,.8,.95],
                             [.0,.08,.13,.15,.17,.2,.23,.25],
                             [.25,.28,.30,.35,.40,.45,.5],[.0,.005,.018,.033,.06]):
        U,eq=game(m,g,a,l,k,0)
        counts={2-e.count('O') for e in eq}
        expected={i for i,v in [(2,U['R','R']),(1,-U['R','R'])] if v>=-1e-11}
        check(counts==expected,(a,l,g,m,k,U,eq))
        count+=1
    return count,delta,joint


def sensitivity_rows():
    """Use the two tariff cuts in Table 3 to calculate equilibrium profits and counts."""
    rows=[]
    targets=[(0,.03,-.00815,.06085,1,2),(.1,.03,.00511,.06500,2,2),
             (.1,.05,-.00833,.07500,1,2),(.2,.05,.00469,.07500,2,2)]
    for a,cut,pA,pB,nA,nB in targets:
        quoted=((.25,.30,.35-cut),(.25-cut,.30,.35))
        res=[]
        for c,val,n in zip(quoted,(pA,pB),(nA,nB)):
            M,g=geom(*c)
            U,eq=game(M,g,a)
            pi=U['R','R']
            near(pi,val,5.01e-6)
            check({2-z.count('O') for z in eq}=={n},('Table 3',c,a,eq))
            res.append((pi,n))
        rows.append((a,cut,*[i[0] for i in res],*[i[1] for i in res]))
    near(profit(.2475,.297,.297,.1),-.00122569444444)
    return rows

def coverage_checks():
    """Direct demand when buyers may abstain. Compare best values with the text."""
    n=0
    for v in [2,2.5,3.5,6]:
        for j in range(21):
            x=j/20
            for i in range(j+1,21):
                y=i/20
                p,r,share=pay_price(x,y,0,0)
                check(max(p,r)<=1+1e-12,'baseline price cap')
                # Left firm has the lower delivered price on [0, cutoff].
                def served(bid):
                    if bid>v:
                        return 0
                    cutoff=quantity(x,y,0,0,bid,r)
                    length=sqrt(v-bid)
                    return max(0,min(cutoff,x+length)-max(0,x-length))
                near(share,served(p))
                for bid in [v*k/100 for k in range(101)]+[p]:
                    check(bid*served(bid)<=p*share+1e-10,'outside option')
                    n+=1
            for bid in [v*k/100 for k in range(101)]+[v-.25]:
                rad=sqrt(v-bid)
                share=min(1,x+rad)-max(0,x-rad)
                check(bid*share<=v-.25+1e-10,'monopoly')
                if x==.5 and bid==v-.25:
                    near(share,1.)
                n+=1
    return n

def derivative_checks():
    # On (h,S), C(u,r)=r+(S-r) Q(2u)/2. At interior locations,
    # compare analytic comparative statics to centred differences.
    n=0
    for l in (0,.1,.2,.4,.6,.8,.95):
        for j in range(1,240):
            r=.30+j/1000
            g=.55-r
            d=sep(g,0,l)
            if not .01<d<.999:
                continue
            eps=1e-6
            diff=(profit(.25,.30,r+eps,0,l)-profit(.25,.30,r-eps,0,l))/(2*eps)
            cr=1-q(d,l)/2
            cu=g*qp(d,l)
            cur=-qp(d,l)
            cuu=4*l*g
            near(diff,-cr-(1-cu)*cur/(2/3+cuu),2e-8)
            n+=1
    return n


def premium_rows():
    """Switching premium in units of t: identical means, variances 0 and 1/4."""
    lo,hi=F(163,10200),F(1,24)
    rows=[]
    for premium in (F(0),lo/2,lo,(lo+hi)/2,hi,F(1,20),F(1,8),F(3,16),F(1,4)):
        a=4*premium
        for j in range(21):
            theta=F(j,20)
            mu=(F(1,2)-theta)**2
            mixed=(1-a)*mu+a*(theta**2+(1-theta)**2)/2
            check(mixed-mu==premium,'premium must be independent of theta')
        signs=[]
        for cut in [F(3,100),F(5,100)]:
            for s,h,r in [(F(1,4),F(3,10),F(35,100)-cut),
                          (F(1,4)-cut,F(3,10),F(35,100))]:
                m,g=geom(s,h,r)
                pi=J(g,a)-m if a<F(1,2) else F(1,2)-g/2-m
                signs.append(2 if pi>0 else 1 if pi<0 else 'break-even')
        expected=lambda th: 1 if premium<th else (2 if premium>th else 'break-even')
        check(signs==[expected(lo),2,expected(hi),2],('premium threshold',premium,signs))
        rows.append((str(premium),float(premium),float(a),*signs))
    return rows

def export_tables(folder,rows):
    def save(name,header,data):
        with (folder/name).open('w',encoding='utf-8',newline='') as f:
            w=csv.writer(f)
            w.writerow(header.split())
            for row in data:
                w.writerow([f'{x:.12f}' if isinstance(x,float) else str(x) for x in row])
    save('premium.csv','premium_exact premium_over_t alpha A_003 B_003 A_005 B_005',premium_rows())
    save('table3.csv','alpha cut profit_A profit_B firms_A firms_B',rows)
    lines=[]
    # Same parameter nodes as in the vector figure in the working paper.
    for l in [0.,.2]:
        pk=.55-1/(6*(1+l))
        nodes=[.25+.001*i for i in range(51)]+[.30+(pk-.30)*i/90 for i in range(1,91)]+[.45,.475]
        for r in nodes:
            m,g=geom(.25,.3,r)
            lines.append((l,r,m,g,sep(g,0,l),profit(.25,.3,r,0,l)))
    save('figure_recovery.csv','lambda r M g D profit_RR',lines)
    matrix=[]
    for f in [0.,.01]:
        U,eq=game(.30,.25,fee=f)
        for i,j in product('OFR',repeat=2):
            matrix.append((f,i,j,U[i,j],U[j,i],int(''.join(sorted((i,j))) in eq)))
    save('fee_payoffs.csv','R_fee own rival own_payoff rival_payoff equilibrium',matrix)
    extra=[]
    for r in (.259,.299,.359,.499):
        m,g=geom(.24,.259,r)
        U,eq=game(m,g,0,.8)
        extra.append((r,m,g,sep(g,0,.8),U['R','R'],' | '.join(eq)))
    save('tail_example.csv','r M g D profit_RR equilibria',extra)


def high_alpha_tests():
    # This branch is proved only for lambda = 0 and g <= 1/4. Avoid the 0/0
    # in the interior formula when alpha = 1 by checking H directly.
    count=0
    for j in range(51):
        a=.50+.01*j
        for i,k in product(range(101),repeat=2):
            u,v=i/200,k/200
            hx=H(u,v,a)
            check(hx>=.25-2e-12,('endpoint',a,u,v,hx))
            if (i,k)!=(100,100):
                check(hx>.25,('strict outside endpoints',a,u,v,hx))
            if j==50 and i+k:
                check(hx>=7/24-1e-12,'H1')
            count+=1
    return count

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',dest='out',type=Path)
    args=p.parse_args()
    rows=sensitivity_rows()
    nprem=len(premium_rows())
    nhigh=high_alpha_tests()
    ncoverage=coverage_checks()
    ndiff=derivative_checks()
    tA,tH=arithmetic_checks()
    fee_n,delta,joint=fee_checks()
    ndesign=designs()
    np,nb,nl=direct_deviations()
    npaths,nre=path_checks()
    roots=[root(lambda r:profit(.25,.3,r),a,b) for a,b in [(.25,.3),(.3,.35),(.40,.46)]]
    weighted=[root(lambda r:profit(.25,.3,r,0,.2),a,b) for a,b in [(.25,.3),(.35,.41),(.42,.46)]]
    lines=[
        'Extensions | transport coefficient t = 1 | all charges per entrant',
        f'PASS: {len(rows)} sensitivity rows in Table 3 and the further 1% cut',
        f'PASS: {nprem} exact premiums including both boundaries and 21 client types each',
        f'PASS: {nhigh} marginal revenue bounds, equal weights and alpha between 1/2 and 1',
        f'PASS: {ncoverage} price and sales checks with abstention',
        f'PASS: {ndiff} finite-difference checks of the local comparative static',
        'PASS: baseline tables, threshold identities and counterexample (exact fractions)',
        'PASS: 1000 heterogeneity values, 501 preference values, 100 sharp floor witnesses',
        f'PASS: {ndesign} weighted service designs, private-column and diagonal tests at 7 block sizes',
        f'PASS: {np} price subgames, {nb} unilateral price tests, {nl} location tests',
        f'PASS: {fee_n} zero-fee games, all nine contract profiles per game',
        f'PASS: {npaths} entry paths, {nre} with a strict hiatus and return, away from thresholds',
        'PASS: fee boundary cases and 150 positive-or-zero small fees at all Table 1 prices',
        f'Original break-even quotes: {roots}',f'Weighted quotes (lambda=.2): {weighted}',
        f'Discount A break-even alpha: {tA} = {float(tA):.10f}',
        f'Table 1 hiatus closes at alpha: {tH} = {float(tH):.10f}',
        f'Fee threshold at r=.30: {delta:.10f}, upper equality 0.125',
        f'Fees + nonuniform weights, r=.25,.30,.35,.40,.46: {joint}',
        'O denotes exit, F dedicated, R pooled. Ignore reflections and player order.',
        f'Distance floors, lambda = 0, .2: {distance_floor(0):.10f}, {distance_floor(.2):.10f}',
        'These numerical checks provide no empirical calibration or formal verification.'
    ]
    print('\n'.join(lines))
    if args.out:
        args.out.mkdir(parents=True,exist_ok=True)
        export_tables(args.out,rows)
        (args.out/'extension_checks.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
        with (args.out/'extension_profiles.csv').open('w',encoding='utf-8',newline='') as f:
            w=csv.writer(f)
            w.writerow(['scenario','alpha','lambda','common','R_fee','s','h','r','M','g','D_RR','net_RR','net_FF','net_RF','net_FR','net_RO','net_FO','pure_equilibria'])
            for a,l,k,fee in [(0,0,0,0),(.1,0,0,0),(.2,0,0,0),(0,.2,0,0),(0,0,0,.01),(0,.2,.005,.001)]:
                cases=[('quote',.25,.30,r) for r in [.25,.30,.35,.40,.46]]+[
                    ('A.03',.25,.30,.32),('B.03',.22,.30,.35),('A.05',.25,.30,.30),
                    ('B.05',.20,.30,.35),('A.05 x .99',.2475,.297,.297)]
                for label,s,h,r in cases:
                    m,g=geom(s,h,r)
                    U,eq=game(m,g,a,l,k,fee)
                    nums=[m,g,sep(g,a,l)]+[U[i,j] for i,j in ['RR','FF','RF','FR','RO','FO']]
                    w.writerow([label,a,l,k,fee,s,h,r,*[f'{x:.10f}' for x in nums],' | '.join(eq)])
if __name__=='__main__':
    main()
