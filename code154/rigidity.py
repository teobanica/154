"""Product partitions in the no-minimal-column argument, Section 9."""


def partitions(n, cap):
    if not n:
        yield ()
    for a in range(1, min(n, cap) + 1):
        for rest in partitions(n - a, a):
            yield (a,) + rest


def check():
    # Conditional upper bounds, by size of the complement.
    upper = (0, 0, 0, 1, 1, 1, 2, 3, 3, 4, 5, 5, 6, 7, 8, 9, 10)
    b = tuple(10 - u for u in reversed(upper))
    print("degree lower bounds", *b)
    assert all(b[n] > n - 2 for n in range(3, 9))
    print("size, number of partitions, minimum singletons at each loss, survivors")
    for n in range(9, 15):
        candidates = list(partitions(n, n))
        survivors = []
        minima = []
        for loss in range(n - b[n] + 1):
            viable = []
            for p in candidates:
                count = p.count(1)
                if loss == 0 and count:
                    continue
                if sum(2 * b[a] - 1 for a in p) > 2 * (n - loss) - b[n]:
                    continue
                viable.append(count)
                if count <= 4 + 4 * loss:
                    survivors.append((loss, p))
            minima.append(min(viable, default="-"))
        print(n, len(candidates), minima, survivors)
        assert survivors == ([(0, (13,))] if n == 13 else [])


if __name__ == "__main__":
    check()
