"""Integer checks for the eight choices of switches in order sixteen."""
from collections import Counter
from itertools import combinations, product
import sys


M = 4
N = M * M
A, B, C, D = range(M)
# Each triple lists a central block and its two partners.
SWITCHES = ((A, B, D), (B, C, D), (C, A, D))
SITES = tuple(product(range(M), repeat=2))


def walsh(a, b):
    """Character (-1)^(a dot b) on two binary coordinates."""
    return (-1) ** bin(a & b).count("1")


def mode(i, j):
    """Twice the unit vector g_ij. Group addition is bitwise XOR."""
    return tuple(walsh(a, i ^ j) if h == i else 0 for h, a in SITES)


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in range(N)) for i in range(N))


def swap(u, v):
    return matrix(lambda i, j: u[i] * v[j] + v[i] * u[j])


def multiply(x, y):
    cols = tuple(zip(*y))
    return tuple(tuple(sum(a*b for a, b in zip(row, col)) for col in cols)
                 for row in x)


def coeffs(selected):
    """Give integer coefficients for H = 4U, one per variable."""
    out = []
    for i in range(M):
        u = mode(i, i)
        out.append(matrix(lambda a, b: u[a] * u[b]))
    for tag, (i, j, k) in enumerate(SWITCHES):
        u, v = mode(i, j), mode(i, k)
        x, y = mode(j, i), mode(k, i)
        if tag not in selected:
            out.extend((swap(u, x), swap(v, y)))
            continue
        for sign in (1, -1):
            # In the switched product, the two 1/sqrt(2) factors
            # combine to 1/2, applied here to the central vector.
            sums = tuple(a + sign*b for a, b in zip(u, v))
            assert all(a % 2 == 0 for a in sums)
            short = tuple(a // 2 for a in sums)
            long = tuple(a + sign*b for a, b in zip(x, y))
            assert sum(a*a for a in short) == 2
            assert sum(a*a for a in long) == 8
            out.append(swap(short, long))
    return out


def cell(i, a, j, b, selected):
    """Predict the variable label independently, by half-block geometry."""
    if i == j:
        return i
    for tag, (center, left, right) in enumerate(SWITCHES):
        if center in (i, j):
            other = j if center == i else i
            if other not in (left, right):
                continue
            if tag in selected:
                # g_center,left and g_center,right have ratio w(t,left+right).
                t = a if i == center else b
                second = walsh(t, left ^ right) == -1
            else:
                second = other == right
            return M + 2*tag + int(second)
    raise AssertionError("Off-block cell without a coefficient")


def check(selected):
    terms = coeffs(selected)
    assert len(terms) == 10
    for r, (i, a) in enumerate(SITES):
        for c, (j, b) in enumerate(SITES):
            t = cell(i, a, j, b, selected)
            real_sign = walsh(a ^ b, i ^ j)
            assert terms[t][r][c] == real_sign
            assert sum(abs(T[r][c]) for T in terms) == 1
            # Independent row and column signs recover the character table.
            assert (walsh(a, i)*real_sign*walsh(b, j)
                    == walsh(a, j)*walsh(b, i))

    zero = matrix(lambda i, j: 0)
    for T in terms:
        assert T == tuple(zip(*T))
    for T, S in combinations(terms, 2):
        assert multiply(T, S) == zero  # The reverse order follows by transpose.
    squares = [multiply(T, T) for T in terms]
    assert matrix(lambda i, j: sum(P[i][j] for P in squares)) == matrix(
        lambda i, j: N if i == j else 0)

    counts = Counter(sum(any(row) for row in T) for T in terms)
    k = len(selected)
    profile = tuple(counts[i] for i in (4, 8, 10))
    assert profile == (4, 6 - 2*k, 2*k)
    return profile


def main():
    if sys.version_info < (3, 9) or not __debug__:
        raise SystemExit("Use Python 3.9 or later with assertions enabled.")
    print("Selected centers     classes meeting 4, 8, 10 rows")
    profiles = set()
    for k in range(4):
        for selected in combinations(range(3), k):
            profile = check(selected)
            profiles.add(profile)
            names = "".join("ABC"[t] for t in selected) or "none"
            print(f"{names:<20} {profile}")
    assert len(profiles) == 4
    print("PASS: 8 decompositions, 4 distinct row profiles, one common real point.")


if __name__ == "__main__":
    main()
