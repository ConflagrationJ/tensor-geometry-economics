"""Independent row-antichain count of balanced vertices for exactly six players.

The rows are players, the columns are active coalitions.  Positive balancing
weights force distinct row types to form an antichain of nonempty sets.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import factorial, prod
from pathlib import Path
import json
import numpy as np


def lookup(r):
    permutations_arr = list(permutations(range(r)))
    return np.array([[sum(1 << p[i] for i in range(r) if mask >> i & 1)
                      for mask in range(1 << r)] for p in permutations_arr], np.int64)


def canonical(masks, table):
    images = np.sort(table[:, masks], axis=1)
    # Base 64 uniquely encodes an ordered tuple of at most six six-bit masks.
    scores = images @ (64**np.arange(len(masks), dtype=np.int64))
    return tuple(int(x) for x in images[scores.argmin()]), int(np.sum(scores == scores.min()))


def positive_solution(rows, r):
    a = [[Fraction((mask >> j) & 1) for j in range(r)]+[Fraction(1)] for mask in rows]
    for j in range(r):
        v = next((i for i in range(j, len(a)) if a[i][j]), None)
        if v is None:
            return
        a[j], a[v] = a[v], a[j]
        a[j] = [x/a[j][j] for x in a[j]]
        for i in range(len(a)):
            if i != j and a[i][j]:
                a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
    if any(z[-1] != 0 for z in a[r:]):
        return
    if any(z[-1] <= 0 for z in a[:r]):
        return
    return tuple(z[-1] for z in a[:r])


def catalogue(n, r):
    table = lookup(r)
    families, result = {()}, {}
    for s in range(1, n+1):
        more = set()
        for rows in families:
            for m in range(1, 1 << r):
                if all((m & x) != m and (m & x) != x for x in rows):
                    more.add(canonical(rows+(m,), table)[0])
        families = more
        if s < r:
            continue
        for rows in families:
            sol = positive_solution(rows, r)
            if not sol:
                continue
            for p in combinations(range(1, n), s-1):
                bounds = (0,)+p+(n,)
                expanded = tuple(x for j,x in enumerate(rows) for _ in range(bounds[j+1]-bounds[j]))
                key, stab = canonical(expanded, table)
                if key in result:
                    continue
                labels = factorial(n)//(stab*prod(factorial(t) for t in Counter(key).values()))
                weights = positive_solution(key, r)
                columns = [sum(1 << i for i,m in enumerate(key) if m >> j & 1)
                           for j in range(r)]
                result[key] = dict(rows=key, labelled=labels, cols=columns, weights=list(map(str, weights)))
    return list(result.values())


if __name__ == "__main__":
    total = []
    for r in range(1, 7):
        data = catalogue(6, r)
        print(r, len(data), sum(row["labelled"] for row in data), flush=True)
        total.extend(data)
    print("total", len(total), sum(row["labelled"] for row in total), flush=True)
    Path(__file__).with_name("六点行型枚举.json").write_text(
        json.dumps(total, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")

