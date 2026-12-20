from collections import Counter, defaultdict
import csv
from math import fsum, inf, isclose
from pathlib import Path
from random import Random
from statistics import fmean

ROOT = Path(__file__).resolve().parent / "Results"
CAP = 120
TOL_KG = 1e-7
LIMIT = 1 + 1e-10
POOLS = ("Original", "NewFamilies")


def rows(folder, name):
    with (ROOT / folder / (name + ".csv")).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def equal(a, b):
    if not isclose(float(a), float(b), abs_tol=1e-10, rel_tol=1e-11):
        raise ValueError(f"Values differ: {a} and {b}")


def draws(seed, n, resamples):

    state = [seed]
    for i in range(1, 624):
        u = state[-1]
        state.append((1812433253 * (u ^ (u >> 30)) + i) & 0xffffffff)
    rng = Random(0)
    rng.setstate((3, tuple(state + [624]), None))
    return [tuple(int(n * rng.random()) for _ in range(n)) for _ in range(resamples)]


def interval(values, indices):
    ordered = sorted(fsum(map(values.__getitem__, ids))/len(ids) for ids in indices)
    def percentile(p):
        k = p * (len(ordered) - 1)
        j = int(k)
        return ordered[j] + (k-j) * (ordered[j+1] - ordered[j])
    return percentile(.025), percentile(.975)


def mechanics():
    sets = defaultdict(dict)
    by_index = defaultdict(dict)
    for r in rows("MatchedDesign", "candidates"):
        region = r["Set"]
        idx = int(r["Index"])
        triple = tuple(float(r[k]) for k in ("Central", "Covers", "OtherMaximum"))
        assert int(r["Feasible"]) == (max(triple) <= LIMIT)
        assert idx not in by_index[region]
        by_index[region][idx] = r
        key = r["Family"], r["Form"], r["Package"]
        assert key not in sets[region]
        sets[region][key] = triple
    assert sum(map(len, sets.values())) == 1344
    paired = rows("MatchedDesign", "plate_pairs")
    assert len({(r["Set"],r["Family"],r["Form"]) for r in paired}) == 336
    families = []
    for region, group in sets.items():
        these = {key[0] for key in group}
        assert all(these.isdisjoint(prior) for prior in families)
        families.append(these)
        patterns = Counter()
        excess = 0
        margins = []
        for r in paired:
            if r["Set"] != region:
                continue
            a,b,c,d = [group[r["Family"],r["Form"],p] for p in ("B00","B10","B01","B11")]
            mask = "".join("1" if max(x) <= LIMIT else "0" for x in (a,b,c,d))
            assert mask == "".join(r[k] for k in ("B00","B10","B01","B11"))
            patterns[mask] += 1
            eq = [b[0],c[1],a[2]]
            error = max(abs(x-y) for x,y in zip(d,eq))
            margin = abs(max(eq)-LIMIT) - error
            margins.append(margin)
            equal(r["RecombinedMaximum"], max(eq))
            equal(r["JointMaximum"], max(d))
            equal(r["ResidualBound"], error)
            equal(r["Interaction"], int(mask[0])+int(mask[3])-int(mask[1])-int(mask[2]))
            assert (max(eq)<=LIMIT) == (max(d)<=LIMIT) and margin>0
            plate_only = max(d[:2])<=LIMIT and max(d)>LIMIT
            assert int(r["PlateOnlyFalsePass"]) == plate_only
            excess += plate_only
            if mask == "0001":
                assert min(a[0],a[1],b[1],c[0])>LIMIT
                assert max(b[0],b[2],c[1],c[2])<=LIMIT
                assert r["FailAfterCentral"] == "GussetCoverPlates"
                assert r["FailAfterCover"] == "GussetCentralPlate"
        print(region, dict(patterns), "plate-only false passes", excess,
              "minimum remaining margin", format(min(margins),".8g"))
    return by_index


def summary(candidates, idx, times, policy, cap=CAP):
    usable = {i for i,r in candidates.items() if int(r["Eligible"])}
    feasible = {i for i,r in candidates.items() if int(r["Feasible"])}
    mass = {i:float(r["Mass_kg"]) for i,r in candidates.items()}
    best = min(mass[i] for i in feasible)
    optimal = {i for i in feasible if mass[i] <= best + TOL_KG}
    assert len(optimal)==1
    needed = optimal | {i for i in usable if mass[i] < best - TOL_KG}
    bound = len(needed.union(idx[:12]))
    n = len(idx)
    assert 12<=n<=cap and n==len(set(idx)) and usable.issuperset(idx)
    assert len({candidates[i]["Family"] for i in idx[:12]})==12
    incumbent = inf
    running = [1.]
    tried = set()
    first = hit = None
    for k,i in enumerate(idx,1):
        if k>12:
            assert mass[i] < incumbent-TOL_KG
            if policy.endswith("Prefix"):
                active = sorted((j for j in usable-tried if mass[j] < incumbent-TOL_KG),
                                key=lambda j:(mass[j],candidates[j]["Design"]))
                assert i in active[:cap-k+1]
            if policy=="Mass":
                assert i==min(usable-tried, key=lambda v:(mass[v],candidates[v]["Design"]))
        tried.add(i)
        if i in feasible:
            incumbent = min(incumbent,mass[i])
            first = first or k
        if i in optimal:
            hit = hit or k
        running.append(1-best/incumbent)
        if k>=12 and needed<=tried:
            assert k==n
    certified = needed<=tried
    assert n==cap or certified
    if certified:
        assert n>=bound and (policy!="Mass" or n==bound)
    out = dict(FirstFeasible=first or cap, FirstOptimum=hit or cap,
               AfterFeasibility=(hit or cap)-(first or cap), Queries=n,
               FeasibleReturned=int(first is not None), OptimumReturned=int(hit is not None),
               Certified=int(certified), CertificateBound=bound,
               QueryArea=fsum(running[min(k,n)] for k in range(cap))/cap)
    if times:
        assert len(times)==n and all(x<y for x,y in zip([0.]+times,times))
        out["Loss1800"]=running[sum(t<=1800 for t in times)]
        grid=[0.] + [min(2700.,t) for t in times] + [2700.]
        out["LossArea2700"]=fsum((b-a)*loss for a,b,loss in zip(grid,grid[1:],running))/2700.
        out["LossArea120Queries"]=out["QueryArea"]
    return out


def study(folder, catalogues):
    old = folder=="MatchedDesign"
    if old:
        detail=rows("Discovery","discovery_by_seed")
        comparisons=rows("Discovery","paired_discovery")
        start,n=83001,20
    else:
        detail=rows(folder,"outcomes")
        comparisons=rows(folder,"contrasts")
        start,n=(84001 if folder=="Information" else 85001),64
    draws0=draws(2026101804 if old else 730183,n,2000 if old else 10000)
    runs={}; initials={}; count=0
    for r in rows(folder,"order"):
        pool,method,s=r["Task"],r["Method"],int(r["Seed"])
        idx=list(map(int,r["Indices"].split()))
        times=list(map(float,r.get("Cumulative_s","").split()))
        assert bool(times)==old and pool in POOLS and start<=s<start+n
        assert initials.setdefault((pool,s),idx[:12])==idx[:12]
        assert (pool,method,s) not in runs
        runs[pool,method,s]=summary(catalogues[pool],idx,times,method)
        count+=len(idx)
    assert len(runs)==len(detail)==2*n*(5 if old else 6)
    for r in detail:
        result=runs[r["Task"],r["Method"],int(r["Seed"])]
        for k in set(r)-{"Task","Method","Seed"}:
            equal(result[k],r[k])
    for c in comparisons:
        def series(name):
            return [runs[c["Task"],name,s][c["Metric"]] for s in range(start,start+n)]
        a=series("UpdatedARD")
        if folder=="Ranking":
            mask=c["Restriction"]
            p,b,h=series("DPOF"),series(mask),series("DPOF"+mask)
            if c["Rule"]=="DPOF":
                a,b=p,h
            elif c["Rule"]=="Interaction":
                a,b=[x-y for x,y in zip(a,b)],[x-y for x,y in zip(p,h)]
            else:
                assert c["Rule"]=="UpdatedARD"
            mean_keys=("LeftMean","RightMean")
        else:
            b=series(c["Comparator"])
            mean_keys=("MethodMean","ComparatorMean") if old else ("UpdatedMean","OtherMean")
        d=[x-y for x,y in zip(a,b)]
        l,u=interval(d,draws0)
        for key,value in zip((*mean_keys,"Difference","Lower95","Upper95"),
                             (fmean(a),fmean(b),fmean(d),l,u)):
            equal(c[key],value)
        if c["Metric"] not in {"QueryArea","Loss1800","LossArea2700","LossArea120Queries"}:
            for key,value in zip(("Lower","Tied","Higher"),
                                 (sum(x<0 for x in d),sum(x==0 for x in d),sum(x>0 for x in d))):
                equal(c[key],value)
    print(folder,len(runs),"trajectories,",count,"queries,",len(comparisons),"paired estimates")
    for pool in POOLS:
        row={p:fmean(r["FirstOptimum"] for (g,t,_),r in runs.items() if g==pool and t==p)
             for p in sorted(set(t for _,t,_ in runs))}
        print(pool,"mean capped queries",row)


def certificate_policy(catalogues):
    folder="CertificatePolicy"
    runs={}; initials={}; unrestricted={}
    count=0
    for r in rows(folder,"order"):
        pool,method,s,cap=r["Task"],r["Method"],int(r["Seed"]),int(r["Cap"])
        assert pool in POOLS and 86001<=s<=86064
        assert cap in (120,214 if pool=="Original" else 65)
        assert method in ("Mass","UpdatedARD","DPOF","UpdatedARDPrefix","DPOFPrefix")
        idx=list(map(int,r["Indices"].split()))
        assert initials.setdefault((pool,s),idx[:12])==idx[:12]
        assert (pool,method,s,cap) not in runs
        if not method.endswith("Prefix"):
            other=unrestricted.setdefault((pool,method,s),idx)
            n=min(len(other),len(idx))
            assert other[:n]==idx[:n]
        data=summary(catalogues[pool],idx,[],method,cap)
        if method.endswith("Prefix") or method=="Mass":
            assert data["Certified"] == (data["CertificateBound"]<=cap)
        runs[pool,method,s,cap]=data
        count+=len(idx)
    rr=rows(folder,"outcomes")
    assert len(runs)==len(rr)==1280
    assert len({(r["Task"],r["Method"],r["Seed"],r["Cap"]) for r in rr})==1280
    for r in rr:
        data=runs[r["Task"],r["Method"],int(r["Seed"]),int(r["Cap"])]
        for field in set(r)-{"Task","Method","Seed","Cap"}:
            equal(data[field],r[field])
    pairs=rows(folder,"contrasts")
    assert len(pairs)==112
    samples=draws(730183,64,10000)
    for c in pairs:
        def series(name):
            return [runs[c["Task"],name,s,int(c["Cap"])][c["Metric"]] for s in range(86001,86065)]
        a,b=series(c["Method"]),series(c["Comparator"])
        d=[x-y for x,y in zip(a,b)]
        lo,hi=interval(d,samples)
        for key,value in zip(("LeftMean","RightMean","Difference","Lower95","Upper95"),
                             (fmean(a),fmean(b),fmean(d),lo,hi)):
            equal(c[key],value)
        if c["Metric"]!="QueryArea":
            assert tuple(int(c[k]) for k in ("Lower","Tied","Higher")) == (
                sum(x<0 for x in d),sum(x==0 for x in d),sum(x>0 for x in d))
    print(folder,len(runs),"outcomes,",count,"queries across caps,",len(pairs),"paired estimates")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Use the standard interpreter without optimization.")
    tables=mechanics()
    for part in ("MatchedDesign","Information","Ranking"):
        study(part,tables)
    certificate_policy(tables)
