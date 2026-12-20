#!/usr/bin/env python3
"""Reproduce all platform tables, finite certificates, and independent checks.

Python 3.11+, standard library only. No network, current date or personal paths.
The code does not try to enumerate the 2^4096 labels in the large-n example.
"""
from __future__ import annotations
import argparse
import csv
import itertools
import json
import math
import random
from decimal import Decimal, getcontext
from fractions import Fraction as Q
from pathlib import Path

getcontext().prec = 60
D = Decimal
L2 = lambda v: D(v).ln()/D(2).ln()
A, B, C = (Q(4,5),)*3
VALUE, TASTE, GAP, FIXED = Q(21,10), Q(1,4), Q(2,25), Q(1,4)
M = 3

def clip(x):
    return min(1, max(x, 0))

def linear_cost(z, a=A, b=B, c=C):
    assert 0 <= z <= 1 and 0 < a <= b and c > 0
    return max(a+b+(c-a-b)*z, b+(c-b+a)*z)

def charge(p,t,a=A,b=B,c=C):
    assert 0<=p<=t<=1
    return min(linear_cost(z,a,b,c) for z in [p,t,min(t,max(p,Q(1,2)))])

def game(k, u=GAP, d=TASTE, v=VALUE, F=FIXED):
    V=v-k
    assert 0<=u<d<math.sqrt(2)-1 and 0<V<1
    H=1-u*u
    y=(H+d-u*(1-V))/(3*H)
    x=V/2+u*y
    s=H*(1-y)
    q=y-u*x
    f=(v+k)/2
    R=V*V/4+H*y*y
    W=V*x-x*x/2+d*y-y*y/2-2*u*y*(1-x)-F
    rent_gap=(x*x+y*y)/2-(u+s)*y
    consumers=x*x/2-u*y
    sellers=M-s+y*y/2
    incumb=s*(1-y)-M
    entered=int(R>F)
    return dict(k=k,x=x,y=y,s=s,q=q,f=f,R=R,profit=R-F,W=W,rent_gap=rent_gap,
                buyer_change=consumers,seller_change=sellers,incumbent_change=incumb,
                HHI=1-2*y*(1-y),entered=entered,actual_x=x*entered,actual_y=y*entered,
                actual_W=W*entered,actual_HHI=1-2*y*(1-y)*entered)

def uniform_prices(v,k,d,u,fee):
    # Global E best reply, using reduced single-variable concave objective.
    H=1-u*u
    y=clip((d-u+min(fee,M)+u*(v-k))/(2*H))
    x=(v-k)/2+u*y
    return (v+u*y-x,d-u+min(fee,M)+u*x-y,x,y)

def adopt(s,q,f,u,d,v):
    # Independent, no direct equilibrium formulas. Contraction over clipped demands.
    x=y=0.0
    for _ in range(100):
        xn=clip(v-f+u*y)
        yn=clip(d-u+min(s,M)-q+u*xn)
        if max(abs(xn-x),abs(yn-y))<1e-14:
            return xn,yn
        x,y=xn,yn
    raise AssertionError('adoption did not converge')

def check_game(k,u,d,v,F):
    a=game(k,u,d,v,F)
    x,y,s,q,f,R,W=[a[i] for i in 'x y s q f R W'.split()]
    assert 0<x<1 and Q(1,3)<y<Q(1,2) and 0<s<M and min(f,q)>0
    assert a['buyer_change']+a['seller_change']+a['incumbent_change']+R-F==W
    assert W==R-F+a['rent_gap']<R-F
    assert (f-k)*x+q*y==R and uniform_prices(v,k,d,u,s)==(f,q,x,y)
    assert v+u*y-f==x and d-u+u*x+s-q==y
    assert 1-s/(1-y)==u*u and f-x+u*y==k and f+x-u*y==v
    # Switch from exact fractions to numeric global price deviations.
    k,u,d,v,x,y,s,q,f,R=map(float,[k,u,d,v,x,y,s,q,f,R])
    p0=s*(1-y)
    maxgain=0
    for j in range(41):
        alt_s=j/10
        _,ya=adopt(alt_s,q,f,u,d,v)
        maxgain=max(maxgain, (alt_s*(1-ya) if alt_s<=M else 0)-p0)
    for m,j in itertools.product(range(-2,11),repeat=2):
        af,aq=v+m/4-1, j/4
        xa,ya=adopt(s,aq,af,u,d,v)
        maxgain=max(maxgain,(af-k)*xa+aq*ya-R)
    assert maxgain<1e-10
    return maxgain

def blockbits(u):
    """No direct slack. Mixed-radix sphere layer, including u=0."""
    if not u:
        return 0,0,0,0,0
    r=math.isqrt(2*u-1)+1
    dim=r+2
    ceil_log_dim=(dim-1).bit_length()
    ell=(u+ceil_log_dim+r-1)//r
    e=u+ceil_log_dim+2*ell
    assert e<=dim*ell and 2**(e-2*ell)>=dim*2**u
    # Distribute e binary digits as evenly as possible across dim positions.
    lo,extra=divmod(e,dim)
    digit_bits=[lo+1]*extra+[lo]*(dim-extra)
    assert max(digit_bits)<=ell and sum(digit_bits)==e
    # A digit of precision l_i lies in [0,2^l_i), radix 2^(l_i+1).
    k=dim+e
    return dim,ell,e,k+1,k+2

def safe_finite(n,h):
    """Rational outward bounds for the paper's equal-price t=p contract."""
    assert 0<=h<=n
    assert (Q(1061,1000)-1)**2*(1-Q(3,50)**2)>Q(3,50)**2
    assert Q(1061,1000)**10<2
    assert (1-Q(3,50)**2)*Q(159,10)/32>Q(495,1000)
    assert Q(99,100)**50>Q(1,2)
    J=Q(251,50)
    low=max(0, (A+B)*(n-J)+(C-A-B)*h,
            B*(n-J)+(C-B+A)*max(0,h-J))/n
    u=min(h,n-h)
    dim,ell,e,ia,ea=blockbits(u)
    ia+=n-2*u
    if 2*h<=n:
        ea+=n-2*u
    up=min(A*ia+B*ea+C*h,A*n+B*(n-h)+C*h)/n
    assert low<=up
    highcost,lowcost=game(up),game(low)
    assert highcost['profit']<=lowcost['profit'] and highcost['W']<=lowcost['W']
    private='yes' if highcost['profit']>0 else 'no' if lowcost['profit']<=0 else 'unresolved'
    welfare=('zero' if private=='no' else 'unresolved' if private=='unresolved' else
             'positive' if highcost['W']>0 else 'negative' if lowcost['W']<0 else 'unresolved')
    return dict(n=n,h=h,safe_lower=low,safe_upper=up,profit_lower=highcost['profit'],
                profit_upper=lowcost['profit'],W_lower=highcost['W'],W_upper=lowcost['W'],
                entry=private,welfare=welfare)

def certify_all(n):
    rows=[safe_finite(n,j) for j in range(n+1)]
    ranges=[]
    for key,group in itertools.groupby(rows,lambda r:(r['entry'],r['welfare'])):
        group=list(group)
        ranges.append(dict(n=n,h_first=group[0]['h'],h_last=group[-1]['h'],
                           entry=key[0],welfare=key[1]))
    assert sum(r['h_last']-r['h_first']+1 for r in ranges)==n+1
    return rows,ranges

def finite(n,t,h,m=16,eps='0.06',den=16,Qbits=16,frac='0.25',price='0.8'):
    """Finite bounds for equal prices. t and h are integer bit counts T,h."""
    assert 0<=h<=t<=n
    a=b=c=D(price)
    X=D(frac)
    theta=1-L2(1+3*D(eps)/(1-X).sqrt())-D(den)/(den+Qbits)
    assert theta>0
    L=L2(m)-L2(1-X)+L2(3)/theta
    slack=L2(m/X)
    bounds=[D(0)]
    for virtual,width in [(a+b,a+b),(b-a,b)]:
        z=(D(h)-slack) if c>=virtual else D(t)
        bounds.append((n*width+(c-virtual)*z-width*L)/n)
    base_theta=1-L2(1+3*D(eps))-D(den)/(den+Qbits)
    P=(a+b+c)/2
    bounds.append(P-(P*L2(m)+((1-base_theta)*n*(a+b-P)+P*L2(3))/base_theta)/n)
    z=min(t,max(h,n//2))
    u=min(z,n-z)
    dim,ell,e,IAb,EAb=blockbits(u)
    IAb+=n-2*u
    if 2*z<=n:
        EAb+=n-2*u
    ub=(a*IAb+b*EAb+c*z)/n
    ub_tree=(a*n+b*(n-h)+c*h)/n
    ub=min(ub,ub_tree)
    spectral=max(bounds)
    delta=1-D(eps)**2
    eta=max(delta*(Qbits-L2(1+D(eps)/delta.sqrt()))/(den+Qbits),delta*delta*D(4)**(-den-1))
    J=L2(m/eta)
    rank_ls=[]
    for virtual,width in [(a+b,a+b),(b-a,b)]:
        direct=max(0,D(h)-J) if c>=virtual else D(t)
        rank_ls.append((width*(n-J)+(c-virtual)*direct)/n)
    floor=max(0,spectral,*rank_ls)
    assert floor<=ub
    def fq(x):
        return Q(str(x))
    gmin,gmax=game(fq(ub)),game(fq(floor))
    return dict(n=n,T=t,h=h,z=z,dim=dim,digit_bits=ell,digit_sum=e,IA=IAb,EA=EAb,
                theta=theta,spectral_lower=spectral,matrix_lower=max(rank_ls),J=J,lower=floor,upper=ub,
                profit_lower=gmin['profit'],profit_upper=gmax['profit'],
                W_lower=gmin['W'],W_upper=gmax['W'],
                decision='yes' if gmin['profit']>0 else 'no' if gmax['profit']<=0 else 'unresolved')

def check_triangle(n,z):
    """Enumerate every link combination in a small one-pass construction.
    Use ternary digits in {0,1} to realize an elementary progression-free set.
    """
    u=min(z,n-z)
    S=[sum(((x>>i)&1)*3**i for i in range(u)) for x in range(2**u)]
    L=max(S)
    M=2**u
    code={s:k for k,s in enumerate(S)}
    exact=set()
    for i,j,l in itertools.product(range(M),range(M+L),range(M+2*L)):
        a,b,twice=j-i,l-j,l-i
        if a not in code or b not in code or twice%2 or twice//2 not in code:
            continue
        assert a==b==twice//2
        for r0,r1 in itertools.product(range(1<<(n-2*u)),repeat=2):
            # The remaining tree compares r0,r1 locally at A or I.
            if 2*z<=n:
                direct=i
                outI=(((i<<u)+code[a])<<(n-2*u)) | r0
                outE=(((i<<u)+code[twice//2])<<(n-2*u)) | r1
                assert outI>>(n-z)==outE>>(n-z)==direct
                if r0!=r1: continue
                outA=((((j-b)<<u)+code[b])<<(n-2*u)) | r0
            else:
                direct=(i<<(n-2*u))+r0
                outE=(direct<<u)+code[twice//2]
                assert outE>>(n-z)==direct
                if r0!=r1: continue
                outI=(direct<<u)+code[a]
                outA=((((j-b)<<(n-2*u))+r1)<<u)+code[b]
                assert outI>>(n-z)==direct
            assert outI==outE==outA and outI not in exact
            exact.add(outI)
    assert exact==set(range(1<<n))
    return len(exact)

def lp_grid(a,b,c,h,t,n):
    """Exhaust dyadic half-bit grid using doubled integer widths."""
    best=min(c*z+a*i+b*j for z,i,j in itertools.product(
        range(2*h,2*t+1),range(2*n+1),range(2*n+1)) if min(z+i,z+j,i+j)>=2*n)
    exact=charge(Q(h,n),Q(t,n),a,b,c)
    assert exact==Q(best,2*n)

def rcrit(field):
    lo,hi=Q(0),Q(1,2)
    for _ in range(72):
        mid=(lo+hi)/2
        if game(charge(mid,mid))[field]>0:
            hi=mid
        else:
            lo=mid
    assert game(charge(lo,lo))[field]<=0<game(charge(hi,hi))[field]
    asdecimal=lambda a: str(D(a.numerator)/D(a.denominator))
    return dict(left=[asdecimal(lo),asdecimal(hi)],right=[asdecimal(1-hi),asdecimal(1-lo)])

def check_auxiliary():
    """Exact half-bit LP enumeration, with the additional pair label."""
    count=0
    for n,r in itertools.product(range(1,6),range(6)):
        N=n+r
        for a,b,c in [(1,1,1),(2,3,2),(3,5,7),(4,4,1)]:
            assert b-a<c<a+b
            bill={z:min(a*i+b*j+c*z for i,j in itertools.product(range(2*N+1),repeat=2)
                  if z+i>=2*N and z+j>=2*N and i+j>=2*n) for z in range(2*N+1)}
            for h in range(N+1):
                for t in range(h,N+1):
                    actual=min(bill[z] for z in range(2*h,2*t+1))
                    wanted=(a+b+c)*n+2*c*r+(a+b-c)*max(0,2*r+n-2*t)+(c-b+a)*max(0,2*h-2*r-n)
                    assert wanted==actual
                    count+=1
    return count

def test_layers():
    """Materialize small mixed-radix layers, entirely independent of ternary test."""
    total=0
    for u in range(1,7):
        d,L,e,ia,ea=blockbits(u)
        lo,extra=divmod(e,d)
        bits=[lo+1]*extra+[lo]*(d-extra)
        layers={}
        for digits in itertools.product(*(range(2**b) for b in bits)):
            z=0
            for b,i in zip(bits,digits):
                z=z*(2**(b+1))+i
            layers.setdefault(sum(i*i for i in digits),[]).append(z)
        vals=max(layers.values(),key=len)
        assert len(vals)>=2**u
        vals=set(vals[:2**u])
        assert max(vals)<2**(d+e) and 2**u+2*max(vals)<=2**ea
        for a,b in itertools.combinations(vals,2):
            assert (a+b)%2 or (a+b)//2 not in vals
        total+=len(vals)
    return total

def coverage_reverse():
    v=Q(219,100)
    d=Q(413,1000)
    k=Q(6,5)
    rows=[]
    for u in (Q(41,100),Q(4,10),Q(0)):
        obj=game(k,u,d,v)
        H=1-u*u
        y=obj['y']
        yu=(2*u*d-(1+u*u)*(1-v+k))/(3*H**2)
        D1=H-2*y+u*(1-(v-k)/2)
        wu=y*(3*obj['x']-2)-D1*yu
        rows.append(dict(v=v,d=d,u=u,W_u=wu,**obj))
    hi,lo,end=rows
    assert all(r['entered'] for r in rows)
    assert hi['W_u']>lo['W_u']>0>end['W_u']
    assert lo['W']<hi['W']<end['W']
    for col in ('buyer_change','incumbent_change','profit','HHI'):
        assert hi[col]<lo[col]
    for col in ('y','x','seller_change'):
        assert hi[col]>lo[col]
    return rows

def asymmetric_tests():
    """Check proposition 5 algebra with exact fractions, including zero losses."""
    rng=random.Random(85124)
    tests=[(Q(0),Q(0),Q(1,5),Q(1,10)),(Q(248,1000),Q(0),Q(249,1000),Q(999,1000)),
           (Q(0),Q(248,1000),Q(249,1000),Q(999,1000)),(Q(248,1000),)*2+(Q(249,1000),Q(1,1000))]
    for _ in range(996):
        j=rng.randint(1,2499)
        a,b=rng.randrange(j),rng.randrange(j)
        V=rng.randint(1+abs(a-b),9999)
        tests.append(tuple(Q(w,10000) for w in (a,b,j,V)))
    k=Q(6,5)
    for a,b,d,V in tests:
        v=k+V
        L=a+b
        H=1-a*b
        O=2+H-L*L/2
        N=H+d-b+L*V/2
        y=N/O
        x=(V+L*y)/2
        s=H*(1-y)
        f=v+a*y-x
        q=y-a*x
        R=V**2/4+(1-L**2/4)*y**2
        W=V*x-x**2/2+d*y-y**2/2-L*y*(1-x)-FIXED
        assert 0<v-f<=v-f+a<1 and 0<s<M and 0<x<1 and Q(1,3)<y<Q(1,2)
        best_reply=(2-L**2/2)*y==d-b+s+L*V/2
        assert best_reply and x==v+a*y-f and y==d-b+b*x+s-q
        assert min(f,q)>0 and R==(f-k)*x+q*y
        assert W==R-FIXED+(x*x+y*y)/2-(a+s)*y<R-FIXED
        assert O>Q(45,16) and N<O/2 and 3*N>O
        D=b-a
        g=Q(1,8)/y-1+3*y/2
        bound=g+(D-2*a)/4+L**2*y/8+a*b*(1-y)
        assert (W-(R-FIXED))/y<bound<0
        if D>0:
            assert y<Q(4,9)-8*D/45
            assert bound<-Q(5,96)-D/15+D/4+D**2/16<0
        yv=L/(2*O)
        xv=(1+L*yv)/2
        assert x*(1+xv)+(y-s-a)*yv>0
        assert V/2+2*(1-L**2/4)*y*yv>0
    return len(tests)

def check_registry():
    """Check equations (29)-(30) and universal decoding when h>n-r."""
    count=0
    keys=0
    for n in range(1,7):
        for r in range(n+1):
            m=n-r
            for a,b,c in [(1,1,1),(2,3,2),(3,5,7),(4,4,1)]:
                cost=[min(a*i+b*j+c*z for i,j in itertools.product(range(2*m+1),repeat=2)
                          if min(z+i,z+j,i+j)>=2*m) for z in range(2*n+1)]
                for h in range(n+1):
                    for t in range(h,n+1):
                        base=(a+b+c)*m+(a+b-c)*max(0,m-2*t)
                        separate=base+(c-b+a)*max(0,2*h-n-r)
                        shared=base+(c-b+a)*max(0,2*h-m)+(b-a)*max(0,2*h-2*m)
                        assert separate==min(cost[2*max(0,h-r):2*t+1])
                        assert shared==min(cost[2*h:2*t+1])
                        assert shared>=separate
                        count+=1
            for h in range(m+1,n+1):
                # The direct decoder is literally the same table for every suffix.
                decoder=tuple(range(2**h))
                output=set()
                for suffix,direct,ia in itertools.product(range(2**r),range(2**h),range(2**m)):
                    if direct % (2**(h-m))!=suffix>>(n-h):
                        continue
                    pref=direct>>(h-m)
                    if ia!=pref:
                        continue
                    at_A=(ia<<r)+suffix
                    at_I=(pref<<r)+suffix
                    at_E=(direct<<(n-h))+(suffix%(2**(n-h)))
                    assert at_A==at_I==at_E and at_I>>(n-h)==decoder[direct]
                    assert at_I not in output
                    output.add(at_I)
                assert output==set(range(2**n))
                keys+=len(output)
    return count,keys

def checks():
    rng=random.Random(483716)
    gain=0
    # Include the zero-network case, strong coverage and near-boundary cases.
    tests=[(GAP,TASTE,VALUE,Q(6,5)),(Q(0),Q(1,4),VALUE,Q(8,5)),
           (Q(41,100),Q(414,1000),Q(6,5),Q(201,1000))]
    for _ in range(997):
        d=Q(rng.randint(1,4140),10000)
        u=d*Q(rng.randrange(1000),1000)
        k=Q(rng.randint(1,2000),1000)
        v=k+Q(rng.randint(1,9999),10000)
        tests.append((u,d,v,k))
    for u,d,v,k in tests:
        gain=max(gain,check_game(k,u,d,v,FIXED))
        # Analytic comparative statics, checked using central differences.
        V=v-k
        H=1-u*u
        res=game(k,u,d,v)
        x,y,s=res['x'],res['y'],res['s']
        yv=u/(3*H)
        xv=Q(1,2)+u*yv
        rv=V/2+2*u*y/3
        wv=x*(1+xv)+(y-u-s)*yv
        yu=(2*u*d-(1+u*u)*(1-V))/(3*H*H)
        xu=y+u*yu
        ru=-2*y*((1-V)+u*(2-3*y))/3
        D1=H-2*y+u*(1-V/2)
        wu=y*(3*x-2)-D1*yu
        assert wv==Q(3,2)*x-D1*yv and 0<D1<H
        assert rv>0 and wv>0 and xu>0 and ru<0
        if wu>=0:
            assert x>Q(2,3) and u>Q(1,3) and yu>0
        for i, grads in enumerate([dict(x=xv,y=yv,R=rv,W=wv),dict(x=xu,y=yu,R=ru,W=wu)]):
            delta=Q(1,10**8)
            if i==1 and not delta<u<d-delta:
                continue
            vals=[game(k,u+i*z,d,v+(1-i)*z) for z in (delta,-delta)]
            for field,grad in grads.items():
                assert abs((vals[0][field]-vals[1][field])/(2*delta)-grad)<Q(1,10**10)
    cap_count=0
    for n in range(1,6):
        for h in range(n+1):
            for t in range(h,n+1):
                for a,b,c in itertools.product(range(1,4),range(1,5),range(1,7)):
                    if a<=b:
                        lp_grid(a,b,c,h,t,n)
                        cap_count+=1
    diagonal=[check_triangle(n,z) for n in range(1,9) for z in range(n+1)]
    registry_cases,registry_keys=check_registry()
    return dict(registry_cases=registry_cases,registry_keys=registry_keys,
                exact_game_tests=len(tests),price_deviations_per_test=210,
                max_deviation_gain=gain,capacity_grid_cases=cap_count,
                constructed_small_diagonals=len(diagonal),matched_keys=sum(diagonal),
                auxiliary_grid_cases=check_auxiliary(),sphere_layer_labels=test_layers(),
                asymmetric_games=asymmetric_tests())

def dest_val(x):
    if isinstance(x,(Q,D)):
        return f'{float(x):.12f}'
    return x

def csvout(path,rows):
    with path.open('w',encoding='utf-8',newline='') as fp:
        writer=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({key:dest_val(val) for key,val in row.items()})

def main(out):
    out.mkdir(parents=True,exist_ok=True)
    tests=checks()
    summary=dict(entry_boundaries=rcrit('profit'),positive_welfare_boundaries=rcrit('W'),
                 checks=tests)
    cases=[]
    for i in range(201):
        r=Q(i,200)
        cases.append(dict(r=r,**game(charge(r,r))))
    csvout(out/'contract_path.csv',cases)
    boxes=[]
    for n in (256,1024,4096,16384):
        for j in range(5):
            h=n*j//4
            row=finite(n,h,h)
            if n==4096:
                assert row['decision']==('yes' if 0<j<4 else 'no')
                if j==2: assert row['W_lower']>0
                if j in (1,3): assert row['W_upper']<0
            boxes.append(row)
    csvout(out/'finite_bounds.csv',boxes)
    safe,ranges=certify_all(4096)
    for row in boxes:
        if row['n']==4096:
            exact=safe[row['h']]
            assert exact['safe_lower']<=Q(str(row['lower']))
            assert exact['safe_upper']==Q(str(row['upper']))
            assert exact['entry']==row['decision']
    csvout(out/'all_4096.csv',safe)
    csvout(out/'ranges_4096.csv',ranges)
    print(ranges)
    other=[]
    for v in (Q(19,10),Q(219,100)):
        for u in (Q(1,5),Q(1,10),Q(0)):
            other.append(dict(v=v,u=u,**game(Q(6,5),u,TASTE,v)))
    csvout(out/'service_reach.csv',other)
    csvout(out/'welfare_reversal.csv',coverage_reverse())
    txt=json.dumps(summary,ensure_ascii=False,indent=2,sort_keys=True)+'\n'
    (out/'checks.json').write_text(txt,encoding='utf-8')
    print(txt)
    for r in boxes:
        if r['n']==4096: print({k:dest_val(v) for k,v in r.items()})
    for row in other: print([dest_val(row[k]) for k in 'v u x y R W HHI'.split()])

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=Path(__file__).resolve().parent/'results')
    main(p.parse_args().out)



