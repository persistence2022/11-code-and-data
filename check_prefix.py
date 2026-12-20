from functools import lru_cache


def first(mask, count):
    prefix = 0
    while mask and count:
        low = mask & -mask
        mask -= low
        prefix |= low
        count -= 1
    return prefix


def enumerate_catalogues(n):
    universe = (1 << n) - 1
    states = transitions = assignments = witnesses = 0

    for feasible in range(1, universe+1):
        assignments += 1
        required = ((feasible & -feasible) << 1) - 1

        @lru_cache(None)
        def outcomes(known, left):
            nonlocal states, transitions
            states += 1
            attainable = (required & ~known).bit_count() <= left
            hits = known & feasible
            active = universe & ~known
            if hits:
                active &= (hits & -hits) - 1
            if not left or not active:
                obtained = bool(hits) and not active
                assert obtained == attainable
                return obtained
            allowed = first(active, left)
            while allowed:
                bit = allowed & -allowed
                allowed -= bit
                transitions += 1
                assert outcomes(known | bit, left-1) == attainable
            return attainable

        for known in range(universe+1):
            for left in range(n-known.bit_count()+1):
                outcomes(known, left)
        outcomes.cache_clear()


    for known in range(universe+1):
        passed = known
        while True:
            active = universe & ~known
            if passed:
                active &= (passed & -passed) - 1
            for b in range(1, active.bit_count()):
                prefix = first(active, b)
                unobserved_best = 1 << (prefix.bit_length()-1)
                feasible = passed | unobserved_best
                needed = ((feasible & -feasible) << 1) - 1
                assert (needed & ~known) == prefix
                outside = active & ~prefix
                while outside:
                    bit = outside & -outside
                    outside -= bit
                    witnesses += 1
                    assert (needed & ~(known | bit)).bit_count() > b-1
            if not passed:
                break
            passed = (passed - 1) & known
    return assignments, states, transitions, witnesses


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    counts = [enumerate_catalogues(n) for n in range(1, 9)]
    print("labels, states, allowed choices, excluded choices with witnesses")
    for n,row in enumerate(counts, 1):
        print(n, *row)
    print("Total", *map(sum,zip(*counts)))
