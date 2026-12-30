"""Order sixteen support theorem. Sites are bits of a 16-bit mask, cells of a 256-bit mask."""
import itertools, collections
H = [(3, 5, 6, 9, 10, 12, 15, 0)] * 4
blocks = [15 << 4 * i for i in range(4)]

def mask(x):
    return sum((u << 4 * i for i, u in enumerate(x)))
S = [mask(x) for x in itertools.product(*H) if sum((u.bit_count() for u in x)) in [2, 4, 8]]

def parts(a):
    return [i for i, b in enumerate(blocks) if a & b]

def orth(a, b):
    """Necessary two-side tests, before the row test."""
    x = a & b
    if not x:
        return True
    if x.bit_count() == 1:
        return False
    if len(parts(x)) == 1:
        i = parts(x)[0]
        m = blocks[i]
        if (a & m).bit_count() == (b & m).bit_count() == 2:
            return False
    return True

def incompatible(A, B):
    return any((not orth(u, v) for u in A for v in B))

def edges(A):
    a, b = A
    return sum((1 << i * 16 + j for i in range(16) if a >> i & 1 for j in range(16) if b >> j & 1)) + sum((1 << i * 16 + j for i in range(16) if b >> i & 1 for j in range(16) if a >> j & 1))
pairs = [(a, b) for a, b in itertools.combinations(S, 2) if a.bit_count() * b.bit_count() == 16 and (not set(parts(a)) & set(parts(b)))]
F = sum((1 << i * 16 + j for i in range(16) for j in range(16) if i // 4 != j // 4))
print(len(S), len(pairs))
ed = {P: edges(P) for P in pairs}
C = collections.Counter()
accepted = []

def go(P, L, f):
    """Enumerate by the least uncovered ordered cell. P chosen, L available, f free."""
    if not f:
        test(P)
        return
    bit = f & -f
    for u in L:
        if ed[u] & bit:
            go(P + [u], [v for v in L if not ed[u] & ed[v] and (not incompatible(u, v))], f ^ ed[u])
from functools import lru_cache

@lru_cache(None)
def signs(u):
    """List possible positive masks after fixing the first sign."""
    opts = []
    for block in blocks:
        x = u & block
        opts.append([m for m in range(16) if m & x >> 4 * len(opts) == m and 2 * m.bit_count() == x.bit_count()])
    return [(u, mask(v)) for v in itertools.product(*opts) if mask(v) & (u & -u)]

def fit(sides, chosen=()):
    if not sides:
        return chosen
    u = sides[0]
    for x, p in signs(u):
        if all((2 * ((p ^ q) & x & y).bit_count() == (x & y).bit_count() for y, q in chosen)):
            v = fit(sides[1:], chosen + ((x, p),))
            if v:
                return v
    return False

def test(P):
    """Apply the polygon test, then verify an actual signed Gram matrix."""
    sides = sorted(sum((list(z) for z in P), []), key=lambda u: len(signs(u)))
    for i in range(16):
        for j in range(i + 1, 16):
            both = [8 // a.bit_count() for a in sides if a >> i & a >> j & 1]
            if i // 4 == j // 4:
                both.append(2)
            if both and 2 * max(both) > sum(both):
                C[sum((a.bit_count() == 2 for a in sides)), 'excluded'] += 1
                return
    witness = fit(sides)
    assert witness and len(witness) == 12
    vectors = [[0 if not u >> i & 1 else 2 * (q >> i & 1) - 1 for i in range(16)] for u, q in witness + tuple(((b, b) for b in blocks))]
    for a, b in itertools.combinations(vectors, 2):
        assert sum((x * y for x, y in zip(a, b))) == 0
    short = sum((a.bit_count() == 2 for a in sides))
    assert short % 2 == 0
    C[short, 'signed'] += 1
    accepted.append(tuple(sorted(tuple(sorted(pair)) for pair in P)))
for j in [(3, 4080), (3, 13296), (15, 240), (15, 816), (51, 13056)]:
    if j[0] != 3:
        pairs = [v for v in pairs if v[0].bit_count() == v[1].bit_count() == 4]
    go([j], [v for v in pairs if not ed[v] & ed[j] and (not incompatible(j, v))], F ^ ed[j])
    print(j, sum(C.values()), sorted(C.items()), flush=True)
    C.clear()
