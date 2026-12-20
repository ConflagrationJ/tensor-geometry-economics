"""Six-site partition theorem. Python 3.10+, standard library, exact integers.

python six_sites.py                 # enumerate cases and check shipped witnesses
python six_sites.py --build         # regenerate certificate.json and counts.json
python six_sites.py --verify FILE   # check a different JSON file

No network access, floating point, or random numbers are used.
Vertices are 0,...,5. A subset is stored as a bit mask. Each support has a
positive vector w/q listing numerators in column order and a common denominator.
A tour is a list of vertices, in cyclic order. A length-one tour is an exit.
Witnesses are zero-based indices of the layers listed in certificate.json.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, gcd, isqrt, prod
from pathlib import Path
import argparse, json

N=6
V=tuple(range(N))
PAIRS=tuple(combinations_with_replacement(V,2))
HERE=Path(__file__).resolve().parent

def ensure(ok,label):
    if not ok:raise ValueError(label)

def fullrank(rows,k):
    """Reduction modulo 17 is exact here. All square minors have modulus <=14."""
    pivot={}
    for m in rows:
        x=[(m>>i)&1 for i in range(k)]
        for i in range(k):
            if x[i]==0:continue
            if i in pivot:
                x=[(a-x[i]*b)%17 for a,b in zip(x,pivot[i])]
            else:
                inv=pow(x[i],-1,17)
                pivot[i]=[(a*inv)%17 for a in x]
                break
    return len(pivot)==k

def supports():
    """Up to row relabeling and equal-weight column permutations."""
    for k in range(1,N+1):
        cols=tuple(range(k))
        # Hadamard bound on a k by k zero-one determinant.
        Q=isqrt((k+1)**(k+1))//(1<<k)
        ensure(Q<17,'modulus too small')
        bits={m:[i for i in cols if (m>>i)&1] for m in range(1,1<<k)}
        for q in range(1,Q+1):
            for w in combinations_with_replacement(range(1,q+1),k):
                if gcd(q,*w)!=1:continue
                R=[m for m in bits if sum(w[i] for i in bits[m])==q]
                if len(R)<k or not fullrank(R,k):continue
                sym=[p for p in permutations(cols) if all(w[i]==w[p[i]] for i in cols)]
                moves=[{m:sum(1<<p[i] for i in bits[m]) for m in R} for p in sym]
                done=set()
                choose=combinations if k==N else combinations_with_replacement
                for rows in choose(R,N):
                    if rows in done or len(set(rows))<k:continue
                    orbit={tuple(sorted(op[m] for m in rows)) for op in moves}
                    done.update(orbit)
                    if not fullrank(rows,k):continue
                    denom=len(sym)*prod(factorial(n) for n in Counter(rows).values())
                    num=len(orbit)*factorial(N)
                    ensure(num%denom==0,'orbit count')
                    C=tuple(sum(1<<i for i,m in enumerate(rows) if (m>>j)&1) for j in cols)
                    ensure(len(set(C))==k and all(C),'repeated or empty support')
                    yield q,w,C,num//denom

def vertices(mask):
    return tuple(i for i in V if (mask>>i)&1)

@lru_cache(None)
def tours(S):
    """All undirected tours, with consecutive traversal of the closing edge."""
    v=vertices(S)
    return tuple(v[:1]+tail for tail in permutations(v[1:])
                 if len(tail)<2 or tail[0]<tail[-1])

def layers(S):
    """Remove the block containing the lowest numbered remaining vertex."""
    if S==0:
        yield ();return
    b=S&-S
    rest=vertices(S^b)
    for r in range(len(rest)+1):
        for others in combinations(rest,r):
            B=b+sum(1<<j for j in others)
            for tour in tours(B):
                for tail in layers(S^B):
                    yield (tour,)+tail

def edge_counts(tour):
    # A loop is counted once. A two-person tour uses its edge twice.
    return Counter(tuple(sorted((i,j))) for i,j in zip(tour,tour[1:]+tour[:1]))

def active(layer):
    return sum(len(c)>1 for c in layer)

ALL=tuple(layers((1<<N)-1))
LHS=tuple(sum((edge_counts(t) for t in l),Counter()) for l in ALL)
BILLS=tuple(active(l) for l in ALL)
ensure(len(ALL)==388 and len(set(ALL))==388,'layer catalog')

def sum_edges(t,w):
    out=Counter()
    for c,a in zip(t,w):
        for pair,v in edge_counts(c).items():out[pair]+=a*v
    return out

# The following packed representation is used ONLY for finding decompositions.
# Witness verification below uses ordinary dictionaries of integer edge counts.
WIDTH=6
UNIT={p:1<<(WIDTH*i) for i,p in enumerate(PAIRS)}
GUARD=sum(32*x for x in UNIT.values())
def pack(M):
    ensure(max(M.values())<32,'packed count overflow')
    return sum(UNIT[p]*a for p,a in M.items())

OPTIONS=sorted((BILLS[i],pack(M),i) for i,M in enumerate(LHS))
LAST={x:(c,i) for c,x,i in OPTIONS}

@lru_cache(None)
def solve(q,budget,edges):
    if q==1:
        c,i=LAST.get(edges,(10**9,-1))
        return (i,) if c<=budget else None
    # Try a layer of at most average cost first. All layers are interchangeable.
    for c,used,i in OPTIONS:
        if c*q>budget:break
        if ((GUARD+edges-used)&GUARD)!=GUARD:continue
        suffix=solve(q-1,budget-c,edges-used)
        if suffix is not None:return (i,)+suffix
    return None

def classify(q,w,C):
    if q==1:return 'partition'
    if min(S.bit_count() for S in C)>=2:
        # It suffices to test one orientation of each nontrivial cut.
        if all(sum(a for a,S in zip(w,C) if S&X and S&~X)>=q
               for X in range(1,1<<(N-1))):return 'cut'
    return 'layers'

def case_proofs(q,w,C,kind,old):
    if kind!='layers':
        if old is not None:ensure(old==[],'unexpected extra layer proof')
        return []
    ensure(max(S.bit_count() for S in C)<=5,'tour assumption')
    target=sum(a for a,S in zip(w,C) if S.bit_count()>=2)
    records=[]
    for index,tours0 in enumerate(product(*(tours(S) for S in C))):
        edges=sum_edges(tours0,w)
        ids=solve(q,target,pack(edges)) if old is None else old[index]
        ensure(ids is not None and len(ids)==q,('wrong witness length',C,index))
        ensure(all(type(i) is int and 0<=i<len(ALL) for i in ids),'invalid id')
        # Exact equality at every pair and every singleton. Setup expenses may fall.
        counts=Counter()
        for i in ids:counts.update(LHS[i])
        ensure(counts==edges,('edge or exit counts',C,index))
        ensure(sum(BILLS[i] for i in ids)<=target,('too many groups',C,index))
        records.append(list(ids))
    if old is not None:ensure(len(records)==len(old),'extra cases')
    return records


def process(old=None):
    tr=[list(map(list,L)) for L in ALL]
    if old is not None:ensure(old['layers']==tr,'layer catalog mismatch')
    cases=[];types=Counter();labeled=Counter();bysize=Counter();checks=0
    for j,(q,w,C,count) in enumerate(supports()):
        kind=classify(q,w,C)
        entry=dict(q=q,w=list(w),masks=list(C),labeled=count,kind=kind)
        data=None
        if old is not None:
            previous=old['cases'][j]
            ensure(all(previous[k]==v for k,v in entry.items()),('support',j))
            data=previous['ids']
            ensure(type(data) is list,'witness list missing')
        entry['ids']=case_proofs(q,w,C,kind,data)
        checks+=len(entry['ids'])
        types[kind]+=1;labeled[kind]+=count;bysize[len(C)]+=count
        cases.append(entry)
    if old is not None:ensure(len(old['cases'])==len(cases),'unread supports')
    counts=dict(types=dict(types),labeled=dict(labeled),support_sizes=dict(sorted(bysize.items())),
                cases=len(cases),labeled_total=sum(labeled.values()),checks=checks,layers=len(ALL))
    ensure(sum(labeled.values())==200214 and checks==28143,'summary mismatch')
    return dict(layers=tr,cases=cases),counts

if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    group=args.add_mutually_exclusive_group()
    group.add_argument('--build',action='store_true')
    group.add_argument('--verify',type=Path,default=HERE/'certificate.json')
    arg=args.parse_args()
    data=None if arg.build else json.loads(arg.verify.read_text(encoding='utf-8'))
    cert,summary=process(data)
    report=json.dumps(summary,indent=2,sort_keys=True)
    if arg.build:
        (HERE/'certificate.json').write_text(json.dumps(cert,separators=(',',':'))+'\n',encoding='utf-8',newline='\n')
        (HERE/'counts.json').write_text(report+'\n',encoding='utf-8',newline='\n')
    print(report)
    print('All cases certified.')

