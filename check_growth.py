"""Exact finite checks of the prescribed minors and their indicator tests.

Uses Python integers. Prints a JSON record and writes no files.
Run with Python 3.10 or later. The optional argument 10 increases the
maximum even matrix size from 8 to 10.
"""
from collections import Counter
import json
import sys


def determinant(matrix, p):
    rows = [a[:] for a in matrix]
    d = 1
    for k in range(len(rows)):
        t = next((j for j in range(k, len(rows)) if rows[j][k] % p), None)
        if t is None:
            return 0
        if t != k:
            rows[t], rows[k] = rows[k], rows[t]
            d = -d
        v = rows[k][k]
        d = d*v % p
        inv = pow(v, -1, p)
        for j in range(k+1, len(rows)):
            u = (rows[j][k]*inv) % p
            if u:
                for i in range(k, len(rows)):
                    rows[j][i] = (rows[j][i]-u*rows[k][i]) % p
    return d % p


def flag(c, i, k, p):
    return determinant([row[:k] for row in c[i:i+k]], p)


def prescribed_matrix(r, p, mask):
    c = [[0]*r for _ in range(r)]
    for k in range(1, r+1):
        for i in range(r-k+1):
            target = 1
            # Zero-based odd i is an even row number in the paper.
            if k % 2 and i % 2 and i != r-k:
                target = mask % 2
                mask //= 2
            pivot = flag(c, i, k-1, p)
            if pivot:
                d = flag(c, i, k, p)
                c[i+k-1][k-1] = (target-d)*pow(pivot, -1, p) % p
            d = flag(c, i, k, p)
            assert d == target if k % 2 else d != 0
    assert mask == 0
    return c


def valuation(x, p, cap):
    if x == 0:
        return cap
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return min(v, cap)


def smith(matrix, p, t):
    """Smith valuations over Z/p^t via successive minimal pivots."""
    mod = p**t
    m = [[x % mod for x in a] for a in matrix]
    answer = []
    while m:
        h, i, j = min((valuation(x, p, t), i, j) for i, row in enumerate(m)
                      for j, x in enumerate(row))
        if h == t:
            answer += [t]*len(m)
            break
        answer.append(h)
        m[i], m[0] = m[0], m[i]
        for row in m:
            row[j], row[0] = row[0], row[j]
        z = p**h
        inv = pow(m[0][0]//z, -1, mod//z)
        rest = []
        for row in m[1:]:
            u = (row[0]//z)*inv % (mod//z)
            rest.append([(a-u*b) % mod for a, b in zip(row[1:], m[0][1:])])
        m = rest
    assert answer == sorted(answer)
    return answer


def run(r, p):
    m = r//2
    num = 2**(m*(m-1)//2)
    b = 4*r
    centers = Counter()
    signatures = set()
    checks = 0
    independent = 0
    for mask in range(num):
        c = prescribed_matrix(r, p, mask)
        signature = []
        sizes = []
        for t in range(1, 2*b+1):
            rw = [max(u, t-2*r-u) for u in range(1, r+1)]
            cw = [v+max(0, t-b) for v in range(1, r+1)]
            matrix = [[p**(rw[i]+cw[j])*c[i][j] for j in range(r)] for i in range(r)]
            vals = smith(matrix, p, t)
            # Negative logarithms in base p of the normalized power sums.
            logs = [sum(max(0, t-h-j) for h in vals) for j in range(t+1)]
            size = r*min(t, b)+sum(min(t, 2*r+2*i) for i in range(1, r+1))
            sizes.append(size-logs[0])
            predicted = sum(min(t, 2*j) + min(t, 5*r+2*j-1) for j in range(1, r+1))
            assert sizes[-1] == predicted
            if t > b:
                continue
            signature.extend(logs)
            # Reconstruct the truncated valuations independently from the means.
            lengths = [logs[j]-logs[j+1] for j in range(t)]
            recovered = [t-sum(v >= k for v in lengths) for k in range(1, r+1)]
            assert recovered == vals
            for k in range(1, r+1):
                off = t-2*r-k+1
                if off % 2 or not 1 <= off//2 <= r-k+1:
                    continue
                i = off//2-1
                low = sum(sorted(rw)[:k])+sum(cw[:k])
                test = recovered[k-1] < t and sum(recovered[:k]) == low
                assert test == bool(flag(c, i, k, p))
                if k % 2 and i % 2 and i+k < r:
                    cutoff = i+1+2*k
                    j = t-cutoff
                    assert 1 <= j < t
                    assert logs[j] == k*cutoff-low-int(not test)
                    independent += 1
                checks += 1
        assert sizes[-1] == 7*r*r+r
        layers = [a-b for a, b in zip(sizes, [0]+sizes)]
        assert layers == sorted(layers, reverse=True) and min(layers) >= 0
        centers[tuple(sizes)] += 1
        signatures.add(tuple(signature))
    assert len(signatures) == num and checks == r*(r+1)//2*num and len(centers) == 1
    assert independent == m*(m-1)//2*num
    return dict(prime=p, matrix_size=r, group_log_order=7*r*r+r, matrices=num,
                minor_tests=checks, distinct_indicator_distributions=len(signatures),
                single_moment_bit_tests=independent,
                distinct_hyperbolic_centers=len(centers),
                largest_common_center_family=max(centers.values()))


if __name__ == '__main__':
    cap = int(sys.argv[1]) if len(sys.argv)>1 else 8
    print(json.dumps([run(r, p) for r in range(2, cap+1, 2)
                      for p in (2, 3, 5)], indent=2))
