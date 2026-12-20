"""Alternate exact certificate audit for the six-site partition theorem.

Run the row-antichain enumeration first. No import of the generator or its
verifier. Tour and witness lists are compared as multisets, independent of order.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction
from itertools import permutations
from math import gcd
from pathlib import Path
import json
from 独立六点核验 import lookup, canonical, positive_solution

here = Path(__file__).parent
if not __debug__:
    raise SystemExit("Run Python without -O to keep all certificate checks enabled.")
folder = here if (here / "certificate.json").is_file() else here.parent / "management" / "six_site"
payload = json.loads((folder/"certificate.json").read_text(encoding="utf8"))
counts = json.loads((folder/"counts.json").read_text(encoding="utf8"))
catalogue = json.loads((here/"六点行型枚举.json").read_text(encoding="utf8"))
representatives = {tuple(r["rows"]): r["labelled"] for r in catalogue}
tables = [None]+[lookup(k) for k in range(1, 7)]
assert len(representatives) == len(catalogue)
V = tuple(range(6))
zero = (0,)*21


def edge(i, j):
    u, v = min(i, j), max(i, j)
    return u+v*(v+1)//2


def entries(pairs):
    vector = [0]*21
    for i,j in pairs:
        vector[edge(i, j)] += 1
    return tuple(vector)


def totals(a, b, scale=1):
    return tuple(x+y*scale for x,y in zip(a, b))


def cycle(t):
    return entries((v, t[k-1]) for k,v in enumerate(t))


@lru_cache(None)
def circuits(mask):
    return frozenset(cycle(p) for p in permutations(i for i in V if mask >> i & 1))


def layer(record):
    assert all(len(c) >= 1 for c in record)
    assert sorted(i for c in record for i in c) == list(V)
    v = zero
    for c in record:
        v = totals(v, cycle(c))
    return v, sum(len(c) > 1 for c in record)


all_layers = [layer(item) for item in payload["layers"]]
possible = {entries(zip(V, order)) for order in permutations(V)}
assert len(all_layers) == len(possible) == 388
assert {e for e,c in all_layers} == possible
kinds, labeled, sizes = Counter(), Counter(), Counter()
examined = accepted = adjusted = active_savings = 0
for case in payload["cases"]:
    masks = case["masks"]
    q, w = case["q"], case["w"]
    k = len(masks)
    assert len(w) == k and min(w) > 0 and min(masks) >= 1 and max(masks) <= 63
    assert gcd(q, *w) == 1 and q > 0
    rows = tuple(sum(1 << j for j,m in enumerate(masks) if m >> i & 1) for i in V)
    assert positive_solution(rows, k) == tuple(Fraction(a, q) for a in w)
    key, _ = canonical(rows, tables[k])
    assert representatives.pop(key) == case["labeled"]
    singleton = any(m.bit_count() == 1 for m in masks)
    cover = min(sum(a for a,m in zip(w, masks) if (m & s) not in (0, m))
                for s in range(1, 63))
    if q == 1:
        kind = "partition"
    elif (not singleton) and cover >= q:
        kind = "cut"
    else:
        kind = "layers"
    assert case["kind"] == kind
    kinds[kind] += 1
    labeled[kind] += case["labeled"]
    sizes[str(k)] += case["labeled"]
    if kind != "layers":
        assert case["ids"] == []
        continue
    assert max(m.bit_count() for m in masks) <= 5
    target = sum(a for a,m in zip(w, masks) if m.bit_count() > 1)
    # Dynamic convolution of ALL edge multisets, quotienting rotations and
    # reversal by actual equality of edge-count vectors, not ordering tests.
    wanted = Counter({zero: 1})
    for m,a in zip(masks, w):
        new = Counter()
        for partial, mult in wanted.items():
            for tour in circuits(m):
                new[totals(partial, tour, a)] += mult
        wanted = new
    got = Counter()
    for ids in case["ids"]:
        assert len(ids) == q and all(type(i) is int and 0 <= i < 388 for i in ids)
        edges, spent = zero, 0
        for i in ids:
            x,c = all_layers[i]
            edges = totals(edges, x)
            spent += c
        assert spent <= target
        active_savings += target-spent
        adjusted += int(spent < target)
        got[edges] += 1
        accepted += 1
    examined += sum(wanted.values())
    assert wanted == got
assert not representatives
summary = dict(cases=sum(kinds.values()), checks=examined,
               labeled=dict(labeled), labeled_total=sum(labeled.values()),
               layers=len(possible), support_sizes=dict(sizes), types=dict(kinds))
assert summary == counts and examined == accepted
summary.update(examples_saving_active_groups=adjusted, total_saved_groups=active_savings)
text = json.dumps(summary, indent=2, sort_keys=True)
(here/"六点独立解码结果.json").write_text(text+"\n", encoding="utf8")
print(text)

