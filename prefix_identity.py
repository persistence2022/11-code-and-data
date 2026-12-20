from itertools import product
from functools import lru_cache
import sys

def examine(masses, first, later):


    ok = (False,)*first + (True,) + later
    optimum = masses[first]
    n = len(masses)

    @lru_cache(None)
    def walk(active, left, hit, descending):
        if not active or left == 0:
            return {(hit, hit and not active, 0, 0)}
        width = min(left, len(active))
        positions = (width-1,) if descending else range(width)
        outcomes = set()
        for j in positions:
            chosen = active[j]
            remaining = tuple(k for k in active if k != chosen
                              and (not ok[chosen] or masses[k] < masses[chosen]))
            children = walk(remaining, left-1, hit or chosen == first, descending)
            for got, proved, steps, at in children:
                when = 0 if hit or not got else (1 if chosen == first else 1+at)
                outcomes.add((got, proved, steps+1, when))
        return outcomes
    total = 0
    for cap in range(n+1):
        k = first + 1
        good = cap >= k
        start = tuple(range(n))
        all_runs = walk(start, cap, False, False)
        assert all(found == good and cert == good for found, cert, _, _ in all_runs)
        if good:
            assert min(q for _, _, q, _ in all_runs) == k
            rev = walk(start, cap, False, True)
            assert all(at <= min(n,cap)-k+1 for _,_,_,at in rev)
            if len(set(masses)) == n:

                assert all(at == min(n,cap)-k+1 for _,_,_,at in rev)
        total += 1
    return total

def run():
    if not __debug__:
        raise RuntimeError("Run without -O")
    strict = tied = 0
    for n in range(1,9):
        for gaps in product((0,1), repeat=n-1):
            mass=[1]
            for g in gaps:
                mass.append(mass[-1]+g)
            for first in range(n):
                if mass.count(mass[first]) != 1:
                    continue
                for later in product((False,True),repeat=n-first-1):
                    m=examine(tuple(mass),first,later)
                    if all(gaps): strict += m
                    else: tied += m
    print("Lists of size 1 through 8, budgets 0 through list size")
    print("Distinct-mass instances:",strict)
    print("Instances with ties away from the optimum:",tied)
    print("All post-initialization reachability checks passed.")
    print("The reverse-index upper bound was checked for every reachable case.")
    print("The reverse-index identity was checked for distinct masses only.")
if __name__=='__main__':
    run()
