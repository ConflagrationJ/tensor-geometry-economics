"""Independent checks for the paper. No imports from the production implementation.
Python >=3.10, NumPy. Inputs are the synthetic result tables; no finance data.
This audits algebra, examples, and code. It does not certify the underlying preprint.
"""
import argparse
from collections import Counter
from csv import DictReader
from itertools import product
from math import ceil, comb, fsum, isclose, log2, prod, sqrt
import json
from pathlib import Path

import numpy as np

S, R, IMPACT, NOISE = sqrt(10), 1., 2., 2.
checks = 0


def close(a, b, tol=3e-10):
    global checks
    if not isclose(float(a), float(b), rel_tol=tol, abs_tol=tol):
        raise ArithmeticError((a, b))
    checks += 1


def read_table(path):
    with path.open(encoding='utf8', newline='') as f:
        return list(DictReader(f))


def states_and_split(ref):
    # Compute the interaction by a Walsh transform on {0,1}^8.
    # Then use the two residual SVDs, not a prescribed list of eigenvalues.
    n = np.arange(256)
    bits = 1 - 2*((n[:, None] >> np.arange(8)) & 1)
    a,b,c,d = np.split(bits, 4, axis=1)
    ac = (a*c).sum(axis=1)
    pieces = (b*d)*ac[:,None]/2
    t = pieces.sum(axis=1)
    proxy = bits[:, ::2].prod(axis=1)
    h = bits[:,::2]*bits[:,1::2]
    parity = h.prod(axis=1) == 1
    equal = (h[:,0] == h[:,2]) & (h[:,1] == h[:,3])
    assert (t == 2*proxy*equal).all()
    q = lambda mask: (t[mask]@proxy[mask])**2 / ((t[mask]@t[mask])*(proxy[mask]@proxy[mask]))
    for mask, key in ((np.ones(len(t),bool),'independent_q'),
                      (parity,'threewise_q'),(equal,'pairwise_zero_cov_q')):
        close(q(mask), ref['signs'][key])
    close(t.mean(), 0)
    close((t*t).mean(), 1)
    np.testing.assert_allclose(pieces.T@pieces/len(t), .5*np.eye(2))
    # All three-site marginals under parity are unchanged, while all two-scalar
    # correlations conditional on "equal" are zero.
    for skip in range(4):
        cols = [j for j in range(8) if j//2 != skip]
        assert set(Counter(map(tuple,bits[parity][:,cols])).values()) == {2}
    np.testing.assert_allclose(bits[equal].T@bits[equal]/equal.sum(),np.eye(8))
    # Coordinates v in {0,1}^4 select one character at each site.
    chars = np.column_stack([bits[:, [2*i+v[i] for i in range(4)]].prod(1)
                             for v in product((0,1), repeat=4)])
    m = S/(R+2*IMPACT)
    orders = m*pieces
    np.testing.assert_allclose(orders.sum(1), m*t)
    residual = S*t-IMPACT*orders[:,1]
    coef = (chars.T@residual/256).reshape(2,2,2,2)
    np.testing.assert_allclose(chars@coef.ravel(), residual)
    gains = []
    for pair in [(0,1,2,3), (0,3,1,2)]:
        spectrum = np.linalg.svd(coef.transpose(pair).reshape(4,4),compute_uv=False)
        gains.append(np.cumsum(spectrum**2)/(2*(R+2*IMPACT)))
    np.testing.assert_allclose(gains[0],gains[1])
    g = gains[0]
    # Exhaust by exact products. Under W=2sqrt(2), both diagonals cannot be
    # present, and the bounds on the product of the four side dimensions are
    # 7, 2, 1 when the diagonal product is 1, 2, 3.
    def tuples(k, budget):
        if k == 0:
            yield ()
        else:
            for v in range(1,budget+1):
                for row in tuples(k-1,budget//v):
                    yield (v,*row)
    f, F = .256, .64
    tau = (F-f)/(2*sqrt(2))
    byrank = Counter()
    options = []
    for diag, limit in [(1,7), (2,2), (3,1)]:
        assert log2(limit) < sqrt(2)*(2-log2(diag)) <= log2(limit+1)
        for sides in tuples(4,limit):
            ab, bc, cd, da = sides
            w = log2(prod(sides)) + sqrt(2)*log2(diag)
            cap = min(ab*cd,bc*da)*min(diag,2)
            # For diagonal dimension 3 the four side dimensions must be 1.
            if diag == 3:
                assert prod(sides) == 1
            assert cap in [1,2]
            mult = 1 if diag==1 else 2
            byrank[cap] += mult
            options.extend([(cap, f+tau*w)]*mult)
    close(len(options), ref['binary']['single_layouts_below_F'])
    close(sum(1 for _, c in options if c+2*tau<F)**2, ref['binary']['possible_pairs_below_F'])
    assert f+4*tau>F
    options += [(2,f+2*tau),(4,F)]
    staircase = [min(c for k,c in options if k>=rank) for rank in [1,2,4]]
    np.testing.assert_allclose(staircase, ref['binary']['fee_table'])
    attained = float((orders[:,0]*(S*t-IMPACT*orders.sum(1))-.5*R*orders[:,0]**2).mean()-staircase[1])
    close(attained, max(g[rank-1]-fee for rank, fee in options))
    close(attained,ref['binary']['split_net'])
    close(g[-1]-F,ref['binary']['full_net_vs_half'])
    other = S*t-IMPACT*orders.sum(1)
    close((other@other)/256/10,ref['binary']['third_gross'])
    assert all(k/4*(other@other)/256/10 < c for k,c in options)
    # Enforce every step of the deterministic net frontier for the given binary fees.
    for j in range(41):
        goal = j/40*(1-F)
        best = min(c for k,c in [(0,0),*options] if k/4-c >= goal-1e-13)
        assert best+1e-12 >= F*goal/(1-F)
    return dict(equal_states=int(equal.sum()), parity_states=int(parity.sum()),
                layout_count_by_rank=dict(byrank),fees=staircase,gross_SVD=g.tolist(),
                max_deviation_net=attained, sole_net=1-F)


def fixed(path, ref):
    report = {}
    for case,fees in zip(read_table(path/'fixed_entry.csv'),
                         [[.6]*8,[.33]+[.6]*7,[.33]*8], strict=True):
        sets = []
        # Solve the active FOCs as a dense linear system, then test the inactive
        # agents holding other orders fixed. No sorted-cost entry convention.
        for mask in range(256):
            active = [j for j in range(8) if (mask>>j)&1]
            n = len(active)
            x = np.zeros(8)
            if n:
                mat = IMPACT*np.ones((n,n))+(R+IMPACT)*np.eye(n)
                x[active] = np.linalg.solve(mat, np.full(n,S))
            margin = S-IMPACT*(x.sum()-x)
            best = margin/(2*IMPACT+R)
            value = best*(margin-(IMPACT+R/2)*best)
            net = x*(S-IMPACT*x.sum())-R*x*x/2 - np.array(fees)*(x>0)
            if np.all(net+1e-12>=np.maximum(value-fees,0)):
                sets.append((active,value,net))
        close(len(sets),case['pure_subsets'])
        close(sum(0 in active for active,_,_ in sets),case['contains_first'])
        for active,value,net in sets:
            close(len(active),case['pure_active'])
            for i in range(8):
                close(value[i],case['participant_gross' if i in active else 'outsider_gross'])
            close(sum(value[active]),case['total_gross'])
            close(net[0],case['first_net_if_active' if 0 in active else 'first_net_if_inactive'])
        report[case['scenario']]=dict(pure_count=len(sets),participants=len(sets[0][0]),
                                      first_in=sum(0 in x[0] for x in sets))
    # Discount using the two-state Bellman system rather than a geometric sum.
    h,gamma=.2,.95
    values=np.linalg.solve(np.eye(2)-gamma*np.array([[1-h,h],[0,1]]),
                           [1-.33,25/49-.33])
    close(values[0],ref['diffusion']['discounted'])
    report['leader_present_value']=float(values[0])
    report['leader_exits_after_diffusion']=.67/(1-gamma*(1-h))
    return report


def bisect_decreasing(fun, high=1.0):
    lo = 0.
    assert fun(lo)>=-1e-12 and fun(high)<=1e-12
    for _ in range(80):
        mid=(lo+high)*.5
        if fun(mid)>0: lo=mid
        else: high=mid
    return (lo+high)*.5


def quote(m, p, s=S, r=R, sigma=NOISE):
    # Pricing uses the literal binomial distribution. This also covers p=0,1.
    dist = [(i,comb(m,i)*p**i*(1-p)**(m-i)) for i in range(m+1)]
    first = fsum(i*pr for i,pr in dist)
    second = fsum(i*i*pr for i,pr in dist)
    other = fsum(i*comb(m-1,i)*p**i*(1-p)**(m-1-i) for i in range(m))
    def flow(l):
        y = s/(r+l*(2+other))
        return s*y*first/(y*y*second+sigma*sigma)-l
    l = bisect_decreasing(flow, s/(2*sigma)+.01)
    y = s/(r+l*(2+other))
    G = y*(s-l*y*(1+other))-r*y*y/2
    mse = fsum(prob*(s-l*i*y)**2 for i,prob in dist)+l*l*sigma*sigma
    return dict(impact=l,size=y,conditional_gross=G,explained=1-mse/(s*s),mean_active=first)


def endogenous(path,ref):
    rows=read_table(path/'endogenous_symmetric.csv')+read_table(path/'endogenous_pure_candidates.csv')
    for row in rows:
        for k,v in quote(int(row['M']),float(row['prob'])).items():
            close(row[k],v)
    v=[]
    for row in ref['endogenous_symmetric']:
        p=bisect_decreasing(lambda p:quote(8,p)['conditional_gross']-row['fee'])
        close(p,row['prob'])
        data=quote(8,p)
        for k,val in data.items():
            close(val,row[k])
        v.append(dict(p=p,fee=row['fee'],**data))
    # Vary relative depth c from 0.01 to 100 and include one potential entrant.
    count=0
    for m,sigma in product((1,2,8,16,32),(.01,.1,.5,1.,2.,10.,100.)):
        last = quote(m,0.,1.,1.,sigma)
        for p in np.linspace(0,1,51)[1:]:
            now=quote(m,float(p),1.,1.,sigma)
            assert now['conditional_gross']<last['conditional_gross']
            assert now['explained']>last['explained']
            last=now
            count+=1
    # With a large liquidity-noise variance it is possible that D1>G2.
    one=quote(1,1.,1.,1.,10.)
    two=quote(2,1.,1.,1.,10.)
    D1=(1-one['impact']*one['size'])**2/(2+4*one['impact'])
    assert two['conditional_gross']<D1<one['conditional_gross']
    return dict(checked_table_rows=len(rows), extra_monotonicity_pairs=count, mixed=v,
                two_firm_gap=dict(s=1,r=1,sigma=10,G1=one['conditional_gross'],
                                   D1=D1,G2=two['conditional_gross']))

def cost_and_angles(path):
    pairs=Counter(i*j for i in range(1,17) for j in range(1,17))
    test=read_table(path/'cost_quality.csv')
    for row in test:
        u=float(row['required_quality'])
        if u==0:
            close(row['upper_cost'],0.)
            continue
        k=min(x for x in pairs if x>=256*u)
        close(k,int(row['retained_ac'])*int(row['retained_bd']))
        close(.3+.3*log2(k)/8,row['upper_cost'])
        close(max(.3,.6+.6*log2(u)/(8*sqrt(2))),row['lower_cost'])
        close(.6*u,row['random_cost'])
    # Check the strong chord and the non-orthogonal version at endpoint fees.
    count = 0
    for d,xi,delta in product((2,3,16,128,1024),(.01,.2,.5,.9,1.),(0.,.05,.6,.9)):
        vv=-sqrt(2)*log2(d)
        z=np.linspace(2*vv,0.,501)
        psi=lambda u: ((np.sqrt(u)+delta)/(1+delta*np.sqrt(u)))**2
        r=psi(2**vv)**xi
        chord=np.maximum(r,1-(1-r)*z/vv)
        q1=psi(2**z)
        H=q1/((1+xi)/2+(1-xi)*q1/2)**2
        assert np.all(chord+1e-12>=q1**xi)
        assert np.all(q1**xi+1e-12>=H)
        count+=len(z)
    # Attain the residual-direction inequality in a plane with a tangent point.
    tested=0
    for rho in (0.,.02,.25,.5,.75,.98):
        th=np.arcsin(rho)
        direction=np.array([np.cos(th),np.sin(th)])
        residual=np.cos(th)*direction
        close(np.linalg.norm(residual-np.array([1.,0.])),rho)
        for target in np.linspace(0,1,101):
            ang=min(np.pi/2,th+np.arccos(sqrt(target)))
            vec=np.array([np.cos(ang),np.sin(ang)])
            assert (vec@direction)**2+2e-12>=target
            close(vec[0]**2,max(0,sqrt(target*(1-rho*rho))-rho*sqrt(1-target))**2)
            tested+=1
    return dict(cost_rows=len(test),power_checks=count,angular_boundary_checks=tested)


def flow_and_tariffs(ref):
    # At each site the integer port is a net source (+) or sink (-). Match AC and
    # BD directly to compute the target. For the alternatives solve max flow by
    # augmenting paths. C++/graph packages not needed. All capacities in eighths.
    def amount(ports, ab, bc):
        cap=[[0]*6 for _ in range(6)]
        for v,val in enumerate(ports):
            cap[4][v]=max(val,0)
            cap[v][5]=max(-val,0)
            cap[v][(v+1)%4]=cap[(v+1)%4][v]=ab if v%2==0 else bc
        total=0
        while True:
            pred=[-1]*6
            pred[4]=4
            que=[4]
            for u in que:
                for v,x in enumerate(cap[u]):
                    if x>0 and pred[v]==-1:
                        pred[v]=u
                        que.append(v)
                if pred[5]!=-1:
                    break
            if pred[5]==-1:
                return total
            w,v=100,5
            while v!=4:
                w=min(w,cap[pred[v]][v])
                v=pred[v]
            v=5
            while v!=4:
                u=pred[v]
                cap[u][v]-=w
                cap[v][u]+=w
                v=u
            total+=w
    match=lambda a,b:min(abs(a),abs(b)) if a*b<0 else 0
    failed=[0]*4
    count=0
    for ports in product(range(-8,9),repeat=4):
        count+=1
        need=match(ports[0],ports[2])+match(ports[1],ports[3])
        if need==0:
            continue
        good=0
        for i,(x,y) in enumerate(((6,4),(4,6),(8,2),(2,8))):
            can=amount(ports,x,y)
            failed[i]+=can<need
            good+=can>=need
        assert good>0
    close(count,ref['flow']['port_cases'])
    assert failed==ref['flow']['failed_by_layout']
    # Saturate both diagonal tests with opposite net directions when needed.
    # Compare the asymptotic leading constants for alpha=2, rounding capacities UP.
    examples=[]
    h=sqrt(2)-1
    for N in (16,32,64,128,256,1024,4096,16384,65536,2**20):
        J=max(1,round(sqrt(N/4)))
        price=0.
        for j in range(1,J+1):
            strong=ceil(N*(J+j)/(2*J))
            weak=ceil(N*(J-j+1)/(2*J))
            # y in [(j-1)N/J,jN/J], x between y and N.
            assert 2*J*strong>=N*(J+j) and 2*J*weak>=N*(J-j+1)
            price=max(price,2*(strong+weak))
        perim=price+2*(2*J-1)
        assert perim<=2*N+N/J+4*J+2+1e-9
        V=float(N)
        blocks=[]
        while V>1:
            t=N-V/sqrt(2)
            side,ac,bd=ceil(t),ceil(V/sqrt(2)),ceil((1-1/sqrt(2))*V)
            # y=N-z, x in [y,N]. Check both ends of each interval and
            # both endpoints for x. Convexity gives the same bounds inside.
            for z in [h*V,V]:
                y=N-z
                for x in [y,N]:
                    flow_ac=x-t
                    flow_bd=y-t
                    assert t<=side and abs(flow_ac)<=ac+1e-8 and abs(flow_bd)<=bd+1e-8
                    close(t+flow_ac,x,1e-8)
                    close(t+flow_bd,y,1e-8)
            blocks.append(2*side+sqrt(2)*(ac+bd))
            V=h*V
        # For z<=1 use two full sides and a single bit on the longer diagonal.
        blocks.append(2*N+sqrt(2))
        w=max(blocks)
        assert w<=2*N+2+2*sqrt(2)+1e-8
        terms=4*len(blocks)
        examples.append(dict(N=N,perimeter_cost_units=perim,perimeter_leading=2*N+4*sqrt(N),
                             with_diagonal_cost_units=w+2*(terms-1),
                             with_diagonal_leading=2*N+8*log2(N)/log2(1/h),
                             with_diagonal_terms=terms,full_width=2*sqrt(2)*N,
                             log2_q_bound=min(0.,log2(terms)+w/2-sqrt(2)*N)))
    return dict(port_tests=count,failed_individual=failed,failed_joint=0,examples=examples)


def weighted_tests():
    # Only a finite implementation check of the covering lower bounds. The
    # proof for a continuum of real capacities is given in the manuscript.
    rng=np.random.default_rng(8189)
    h=sqrt(2)-1
    samples=0
    slack=1.
    tail_slack=100.
    for N in [256,1024,4096,16384]:
        scales=np.arange(N//4+1,dtype=float)
        reflected=np.arange(2*N+1,dtype=float)
        for B in [-6.,-2.,0.,3.,13.]:
            P=128*(1+max(B,0))
            b=2*N+B
            for k in range(80):
                # Draw extreme and interior layouts with both orientations.
                u,w,v1,v2=rng.dirichlet([1.,.25,.25,.25])*b
                v1/=sqrt(2)
                v2/=sqrt(2)
                if k<40:
                    V=2**rng.uniform(-1,log2(N))
                    v1,v2=V/sqrt(2),V*(1-1/sqrt(2))
                    w=0.
                    u=b-sqrt(2)*V
                v=v1+v2
                score=0.
                for a,d in [(u,w),(w,u)]:
                    # Two internal cuts plus the smaller incident cut of the
                    # active principal diagonal. Use the average endpoint cap.
                    cross=np.minimum(scales-2*N+a+v,d+v-scales)
                    for principal in (v1,v2):
                        lb=np.minimum(cross,min(0.,(a+d)/2+principal-N))
                        score+=np.sum(np.exp2(lb)/(scales+P))
                A=min(u,w)+h*v
                limit=np.log(1/h)-P/(4*(A+P))
                slack=min(slack,float(limit-score))
                assert score<=limit+1e-10
                # Pair of reflected perimeter tests counted only once at z=N.
                u=rng.uniform(0,b)
                w=b-u
                val=np.exp2(np.minimum(0.,np.minimum(w-reflected,reflected-(2*N-u)))).sum()
                assert val<=max(B,0)+5+1e-10
                tail_slack=min(tail_slack,float(max(B,0)+5-val))
                samples+=1
    return dict(samples_per_menu=samples,min_weighted_slack=slack,
                min_perimeter_slack=tail_slack)


def potential_checks():
    import itertools
    rng=np.random.default_rng(20261220)
    count=0
    for _ in range(500):
        m,g=6,7
        lam,r,s=np.exp(rng.uniform(-2,2,3))
        x=rng.normal(size=(m,g))
        fee=rng.random(m)
        i=int(rng.integers(m))
        def compute(y,c):
            total=y.sum(axis=0)
            phi=(s*total[0]-(r+lam)*np.sum(y*y)/2-lam*(total@total)/2-c.sum())
            profit=s*y[i,0]-lam*(total@y[i])-r*(y[i]@y[i])/2-c[i]
            z=(y[:,0]**2/(y*y).sum(1)).sum()
            assert phi+c.sum()<=s*s*z/(2*(r+lam+lam*z))+1e-10
            return phi,profit
        before=compute(x,fee)
        x[i]=rng.normal(size=g)
        fee[i]=rng.random()
        after=compute(x,fee)
        close(after[0]-before[0],after[1]-before[1])
        a=r+2*lam
        k=(r+lam)/a
        f=np.sort(np.exp(rng.uniform(-3,3,m)))
        B=lambda z:s*s*z/(2*(r+lam+lam*z))
        nstar=0
        for n in range(1,m+1):
            G=a*s*s/(2*(r+lam*(1+n))**2)
            D=(r+lam)**2*s*s/(2*a*(r+lam*n)**2)
            close(B(n)-B(n-1),sqrt(D*G))
            if f[n-1]<=sqrt(D*G):
                nstar=n
            q=float(rng.random())
            ratio=(B(n-1+q)-B(n-1))/(B(n)-B(n-1))
            assert ratio<=q**k+1e-9
        exhaustive=max(B(sum(p))-f@p for p in itertools.product([0,1],repeat=m))
        close(exhaustive,B(nstar)-f[:nstar].sum())
        count+=1
    return dict(economies=count,entry_sets_per_economy=2**m)


def mc(path,ref):
    # Derive the exact first absolute and fourth moments under the d=16 sign law.
    # u_i = G_n T^2 + y T (eta - lambda*zeta) - fee.
    d=16
    size=ref['simulated_inputs']['trials']
    absolute=fsum(abs(2*j-d)*comb(d,j) for j in range(d+1))/2**d
    eabs=absolute**2/d
    fourth=(3-2/d)**2
    checks_mc=[]
    for row in read_table(path/'monte_carlo.csv'):
        n=int(row['active'])
        fee=float(row['F'])
        y=S/(1+2*(n+1))
        G=y*(S-IMPACT*n*y-R*y/2)
        close(G-fee,row['analytical_net'])
        var=G**2*(fourth-1)+y*y*(1+IMPACT**2*NOISE**2)
        exact_se=sqrt(var/size)
        z=(float(row['empirical_net'])-G+fee)/exact_se
        net_charge=G-fee-.1*y*eabs
        assert abs(z)<6
        assert abs(net_charge-float(row['additional_per_unit_charge_0_10']))<6*exact_se
        checks_mc.append(dict(n=n,fee=fee,exact_net_with_surcharge=net_charge,
                               exact_standard_error=exact_se,standardized_difference=z))
    return dict(E_abs_T=eabs,E_T_fourth=fourth,comparisons=checks_mc)


def additional_checks(path,ref):
    # Enumerate the maximum rank for every integer total table-row budget.
    # With s=(rows_A+rows_C)/2, t=(rows_B+rows_D)/2, equal allocation within
    # each diagonal is optimal. Ordinary AB/CD product cuts also give a cross-check.
    budget_cases=0
    for d in (2,3,4,5,6,8,10,12,15,16,29,32,60,64,91,96,128,257,512):
        limit=np.zeros(4*d+1,dtype=np.int64)
        for k in range(4,4*d+1):
            l=k//2
            h=k-l
            limit[k]=min((l//2)*(l-l//2),(h//2)*(h-h//2))
        goals=np.arange(1,d*d+1)
        minimal=np.searchsorted(limit,goals)
        formula=2*np.ceil(2*np.sqrt(goals)).astype(int)
        np.testing.assert_array_equal(minimal,formula)
        budget_cases+=len(goals)
    for ex in ref['dense']['examples']:
        close(2*ceil(2*sqrt(ex['retained_pairs'])),ex['minimum_rows'])
    # Recompute the alternative two-stage selection example from its defining
    # potential, with an independently solved inverse-demand system.
    for row in read_table(path/'potential_entry.csv'):
        all_fees = [float(row['first_fee'])]+[float(row['other_fee'])]*7
        def endpoint(group):
            n=sum(group)
            market_weight = S/(R+IMPACT+IMPACT*n)
            val = S*n*market_weight/2
            return val - np.dot(group,all_fees)
        chosen=max(product([1,0],repeat=8),key=endpoint)
        close(endpoint(chosen),row['potential'])
        close(sum(chosen),row['selected_entering'])
        close(chosen[0]*(25/(3+2*sum(chosen))**2-all_fees[0]),row['first_net'])
    # Solve the simultaneous linear response equations independently of (14).
    example=ref['asymmetric']
    pi=np.array(example['probability'])
    fees=np.array(example['fee'])
    l=example['quote']
    a=R+2*l
    H=l*np.tile(pi,(len(pi),1))
    np.fill_diagonal(H,a)
    y=np.linalg.solve(H,np.full(len(pi),S))
    np.testing.assert_allclose(y,example['order'],rtol=2e-10)
    net=a*y*y/2-fees
    assert np.max(abs(np.maximum(net,0)-pi*net)) < 1e-10
    v=pi@y
    dev=(pi*(1-pi))@(y*y)
    close(l*(NOISE**2+v**2+dev), S*v)
    for key,val in quote(2,ref['extra_pure_gap']['mixed']['prob'],1,1,10).items():
        close(val,ref['extra_pure_gap']['mixed'][key])
    # Test the relaxed chords without the production grid.
    test_count=0
    rng=np.random.default_rng(47)
    for _ in range(300):
        d=int(rng.integers(2,8193))
        k=rng.uniform(.5000001,.9999999)
        q0=d**(-sqrt(2))
        q=np.exp(rng.random(800)*np.log(q0))
        def H(x):
            return x/(k+(1-k)*x)**2
        def J(x):
            return x/(k+(1-k)*x)
        for func,fee in [(J,J(q0)),(H,max(H(q0),1+(2*k-1)*np.log(q0)))]:
            assert np.all(1-(1-fee)*np.log(q)/np.log(q0)+2e-12 >= func(q))
            test_count+=len(q)
    return dict(integer_row_targets=budget_cases, extra_chord_points=test_count,
                asymmetric_FOC_max_abs=float(np.max(np.abs(H_diag(y,l,pi)-S))),
                heterogeneous_pricing_gap=float(abs(l*(NOISE**2+v**2+dev)-S*v)))


def H_diag(y,l,pi):
    return (R+2*l)*y+l*(pi@y-pi*y)


def verify(path):
    ref=json.loads((path/'research_checks.json').read_text(encoding='utf8'))
    return dict(binary=states_and_split(ref),fixed=fixed(path,ref),endogenous=endogenous(path,ref),
                costs=cost_and_angles(path),flows=flow_and_tariffs(ref),
                weighted_cover=weighted_tests(),potential=potential_checks(),
                additional=additional_checks(path,ref),
                simulation=mc(path,ref),status='pass',scalar_equalities=checks)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so assertions remain active.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results',type=Path,default=Path(__file__).resolve().parent/'results')
    p.add_argument('--out',type=Path)
    args=p.parse_args()
    report=json.dumps(verify(args.results),indent=2,ensure_ascii=False,allow_nan=False)+'\n'
    if args.out:
        args.out.write_text(report,encoding='utf8')
    else:
        print(report,end='')

