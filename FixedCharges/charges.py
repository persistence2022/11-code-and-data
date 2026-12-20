import sys
from pathlib import Path
from itertools import product
import csv
import math
from decimal import Decimal, ROUND_HALF_UP

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "BudgetBenchmarks"))
import benchmark as b
np = b.np

def choices(cost, cash, mode):
    cum = np.cumsum(cost)
    p = int(np.searchsorted(cum, cash, side="right"))
    spare = cash - (int(cum[p-1]) if p else 0)
    if mode == "Unrestricted":
        return np.flatnonzero(cost <= cash), p
    if mode == "Prefix" or mode == "Mass":
        return np.arange(p), p
    return np.r_[np.arange(p), p + np.flatnonzero(cost[p:] <= spare)], p

def exhaustive():
    blocks = actions = extended = 0
    for n in range(1,7):
        for prices in product((1,2,3), repeat=n):
            c = np.array(prices)
            s = np.cumsum(c)
            for cap in range(int(s[0]), int(s[-1])+1):
                valid,p = choices(c, cap, "Reserve")
                expected = []
                for j in range(n):
                    feasible = all(sum(prices[i] for i in set(range(k+1)) | {j}) <= cap
                                   for k in range(n) if s[k] <= cap)
                    if feasible:
                        expected.append(j)
                    actions += 1
                assert expected == list(valid)
                blocks += 1
                extended += int(len(expected) > p)
    return blocks, actions, extended

def run_policy(modeldata, start, price, cap, mode):
    m,K,ask = modeldata
    live = np.arange(len(m))
    model = b.Scalar(K, min(len(m), cap//int(min(price))))
    chosen = []
    cash = cap
    best = math.inf
    outside = 0
    while len(live):
        if len(chosen) < len(start):
            i = start[len(chosen)]
        else:
            valid,p = choices(price[live], cash, mode)
            if not valid.size:
                break
            j = 0 if mode == "Mass" else valid[model.score(live[valid]).argmin()]
            outside += int(j >= p)
            i = live[j]
        passed,y = ask(i, "Fraction")
        model.update(i,y)
        if passed:
            best = min(best, m[i])
        chosen.append(i)
        cash -= int(price[i])
        assert cash >= 0
        live = live[live != i]
        if len(chosen) >= len(start):
            live = live[m[live] < best-b.TOL]
    return np.array(chosen), outside

def study(name):
    data = [z for z in b.read("MatchedDesign/candidates.csv") if z["Set"] == name and int(z["Eligible"])]
    data.sort(key=lambda z:(float(z["Mass_kg"]),z["Design"]))
    ix = np.array([int(z["Index"])-1 for z in data])
    ixmap = {i+1:j for j,i in enumerate(ix)}
    m = np.array([float(z["Mass_kg"]) for z in data])
    form = np.array([z["Form"] for z in data])
    obj = b.matv5_numeric.load(ROOT/"Results"/"DecisionData"/(name+".mat"))
    C = obj["C"]
    rates = [int((sum(Decimal(str(v)) for v in row)*1000).to_integral_value(rounding=ROUND_HALF_UP))
             for row in C["PilotStageCost"].rows()]
    tariff = dict(zip(("N","V","X1","X2","X3","Lambda"),rates))
    price = np.array([tariff[x] for x in form],dtype=np.int64)
    K = b.covariance(np.array(C["FAugmented"].rows())[ix], form)
    task = (m,K,b.Oracle(obj,ix).query)
    starts = {}
    for z in b.read("CertificatePolicy/order.csv"):
        if z["Task"] == name:
            start = [ixmap[int(i)] for i in z["Indices"].split()[:12]]
            assert starts.setdefault(int(z["Seed"]), start) == start
    assert set(starts) == set(b.STARTS)
    k = next(i for i,z in enumerate(data) if int(z["Feasible"]))
    assert np.count_nonzero(abs(m-m[k])<=b.TOL) == 1
    rows = []
    summary = []
    for pct in (20,30,40):
        cap = (int(price.sum())*pct+99)//100
        for mode in ("Mass","Unrestricted","Prefix","Reserve"):
            results = []
            for seed in b.STARTS:
                start = starts[seed]
                seq,extra = run_policy(task,start,price,cap,mode)
                mandatory = set(range(k+1))
                least = int(price[list(mandatory | set(start))].sum())
                seqcost = np.cumsum(price[seq])
                assert len(set(seq)) == len(seq) and list(seq[:12]) == start
                hit = k in seq
                cert = mandatory.issubset(seq)
                assert not cert or hit
                if mode != "Unrestricted":
                    assert cert == (least <= cap)
                if mode == "Mass" and cert:
                    assert seqcost[-1] == least
                when = int(seqcost[np.flatnonzero(seq==k)[0]]) if hit else cap
                values = [int(least<=cap),int(hit),int(cert),when,int(seqcost[-1]),extra]
                results.append(values)
                rows.append([name,pct,mode,seed,cap,least,*values," ".join(str(ix[i]+1) for i in seq)])
            a = np.array(results)
            summary.append([name,pct,mode,cap,*a[:,:3].sum(0),*a[:,3:5].mean(0),
                            sum(a[:,5]>0),sum(a[:,5])])
    return rows,summary

def write(folder,name,header,rows):
    with (folder/name).open("x",encoding="utf-8",newline="") as out:
        w = csv.writer(out,lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)

if __name__ == "__main__":
    folder = Path(sys.argv[1])
    folder.mkdir(parents=True,exist_ok=False)
    write(folder,"enumeration.csv","States Actions ExpandedSets",[exhaustive()])
    rows,stats = [],[]
    for name in ("Original","NewFamilies"):
        records,summary = study(name)
        rows.extend(records)
        stats.extend(summary)
    write(folder,"runs.csv","Task Percent Policy Seed Cap MinimumCost Reachable Hit Certified CappedDiscovery Spent OutsidePrefix Indices",rows)
    write(folder,"summary.csv","Task Percent Policy Cap Reachable Hits Certificates MeanCappedDiscovery MeanSpent StartsOutside TotalOutside",stats)
