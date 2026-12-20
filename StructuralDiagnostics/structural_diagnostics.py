from collections import Counter
import csv
from dataclasses import dataclass
from io import StringIO
import math
from pathlib import Path
from statistics import mean, median
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "Code" / "Analysis" / "Audit"))
import matv5_numeric as mat

LIMIT = 1.0 + 1e-10
MASS_TOL = 1e-7

LEG, BOLT = 7, 10
STAGES = (1, 0, 1, 1, 1, 1, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2)
POOLS = ("Original", "FixedTest", "NewFamilies")


def require(condition, message):
    if not condition:
        raise ValueError(message)


@dataclass(frozen=True)
class Design:
    name: str
    family: str
    form: str
    package: str
    kg: float
    ratios: tuple
    costs: tuple

    def failures(self):
        return {s for s, v in zip(STAGES, self.ratios) if v is not None and v > LIMIT}

    def other_pass(self):
        return all(v <= LIMIT for j, v in enumerate(self.ratios)
                   if j not in (BOLT, LEG) and v is not None)

    def limits(self):

        return LIMIT / self.ratios[BOLT], self.ratios[LEG] / LIMIT

    def fits(self, b=1.0, f=1.0):
        return (self.other_pass() and b * self.ratios[BOLT] <= LIMIT
                and self.ratios[LEG] / f <= LIMIT)


def read_designs():

    data = {}
    for source in ("Original", "NewFamilies"):
        obj = mat.load(ROOT / "Results" / "DecisionData" / (source + ".mat"), ["C", "S"])
        c, s = obj["C"], obj["S"]
        require(tuple(c["ScreenStage"].vector()) == STAGES, "Screen order differs")
        data[source] = list(zip(c["Mass"].vector(), c["Applicable"].rows(),
                                c["TestMask"].vector(), c["DiscoveryMask"].vector(),
                                s["truth"].rows(), s["stageCosts"].rows()))
    pools = {k: [] for k in POOLS}
    seen = set()
    with (ROOT / "Results" / "MatchedDesign" / "candidates.csv").open(
            encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            task = row["Set"]
            source = "Original" if task == "FixedTest" else task
            index = int(row["Index"]) - 1
            require((source, index) not in seen and 0 <= index < len(data[source]), "Invalid index")
            seen.add((source, index))
            kg, mask, test, discovery, truth, costs = data[source][index]
            name = row["Design"]
            require(test == (task == "FixedTest") and test != discovery, name)
            require(kg == float(row["Mass_kg"]) and kg > 0, name)
            require(len(truth) == len(mask) == 16 and len(costs) == 4, name)
            require(all(math.isfinite(v) and v >= 0 for v in costs), name)
            require(all(math.isfinite(v) for v, a in zip(truth, mask) if a), name)
            ratios = tuple(v if active else None for v, active in zip(truth, mask))
            require(mask[BOLT] and mask[LEG] and ratios[BOLT] > 0 and ratios[LEG] > 0, name)
            require(ratios[14] == float(row["Central"]) and ratios[15] == float(row["Covers"]), name)
            require(max(x for x in ratios[:14] if x is not None) == float(row["OtherMaximum"]), name)
            d = Design(name, row["Family"], row["Form"], row["Package"], kg, ratios, tuple(costs))
            fail = d.failures()
            require((0 not in fail) == bool(int(row["Eligible"])), name)
            require(min(fail, default=3) == int(row["LastStage"]), name)
            require((not fail) == d.fits() == bool(int(row["Feasible"])), name)
            pools[task].append(d)
    require(len(seen) == sum(map(len, data.values())), "Missing candidate")
    require(len({d.name for v in pools.values() for d in v}) == len(seen), "Duplicate name")
    for pool in pools.values():
        pool.sort(key=lambda d: (d.kg, d.name))
    return pools


def stage_accounting(task, pool, reverse):

    order = (1, 3, 2) if reverse else (1, 2, 3)
    reasons = Counter()
    cost = []
    for item in pool:
        failed = item.failures()
        if 0 in failed:
            reasons[0] += 1
            continue
        charge = 0.0
        for stage in order:
            charge += item.costs[stage]
            if stage in failed:
                reasons[stage] += 1
                break
        else:
            reasons["pass"] += 1
        cost.append(charge)
    require(sum(reasons.values()) == len(pool), "Nonexclusive stage counts")
    return dict(Set=task, Order="-".join(map(str, order)), Total=len(pool),
                Eligible=len(cost), Rejected0=reasons[0], Rejected1=reasons[1],
                Rejected2=reasons[2], Rejected3=reasons[3], Passed=reasons["pass"],
                MeanSecondsPerEligible=mean(cost))


def rejection_labels(task, pool):
    rows = [[v for v, s in zip(d.ratios, STAGES) if s == 2 and v is not None]
            for d in pool if min(d.failures(), default=3) == 2]
    counts = [sum(v > LIMIT for v in row) for row in rows]
    return dict(Set=task, RejectedAt2=len(rows), SingleViolation=counts.count(1),
                MultipleViolations=sum(n > 1 for n in counts),
                Stage2Labels=sum(map(len, rows)), Violations=sum(counts),
                Passes=sum(map(len, rows)) - sum(counts))


def selection(task, pool, b, f):
    passing = [d for d in pool if d.fits(b, f)]
    result = dict(Set=task, BoltRatioMultiplier=b, LegReferenceMultiplier=f,
                  Passes=len(passing), PassingFamilies=len({d.family for d in passing}),
                  Minimum="", Mass_t="", MaxRatio="", ControllingScreen="")
    if passing:
        d = passing[0]
        adjusted = list(d.ratios)
        adjusted[LEG] /= f
        adjusted[BOLT] *= b
        mx = max(v for v in adjusted if v is not None)
        control = [str(j+1) for j, v in enumerate(adjusted)
                   if v is not None and abs(v - mx) <= 1e-10]
        result.update(Minimum=d.name, Mass_t=d.kg / 1000, MaxRatio=mx,
                      ControllingScreen=" ".join(control))
    return result


def stability(task, pool):

    relevant = [d for d in pool if d.other_pass()]
    star = next(d for d in relevant if d.fits())
    require(sum(abs(d.kg - star.kg) <= MASS_TOL for d in pool) == 1, star.name)
    b_star, f_star = star.limits()
    lighter = [d for d in relevant if d.kg < star.kg - MASS_TOL]

    def distance(d):
        b, f = d.limits()
        return max(0.0, 1.0 - b, f - 1.0)

    challenger = min(lighter, key=lambda d: (distance(d), d.kg, d.name), default=None)
    entry = distance(challenger) if challenger else math.inf
    exit_margin = min(b_star - 1.0, 1.0 - f_star)
    radius = min(exit_margin, entry)
    require(0 < radius < 1, "Check domain of the perturbation box")


    for delta in (radius - 1e-8, radius + 1e-8):
        winners = [selection(task, pool, 1 + sign*delta, 1 - sign*delta)["Minimum"]
                   for sign in (-1, 1)]
        require((delta < radius) == (winners == [star.name, star.name]), star.name)
    return dict(Set=task, NominalMinimum=star.name, NominalMass_t=star.kg/1000,
                OtherChecksPass=len(relevant), LighterOtherChecksPass=len(lighter),
                BoltUpper=b_star, LegReferenceLower=f_star,
                NearestLighter=challenger.name if challenger else "",
                NearestLighterMass_t=challenger.kg/1000 if challenger else "",
                EntryRadius=entry if challenger else "", OwnMargin=exit_margin,
                RadiusSupremum=radius, WinnerAtBoundary=int(exit_margin < entry))


def form_pairs(task, pool):
    ids = {(d.family, d.package, d.form): d for d in pool if 0 not in d.failures()}
    pairs = [(a, ids[f, p, "X3"]) for (f, p, t), a in ids.items()
             if t == "X1" and (f, p, "X3") in ids]
    diff = [(b.kg - a.kg)/1000 for a, b in pairs]
    return dict(Set=task, Families=len({a.family for a, b in pairs}), Pairs=len(pairs),
                X3Heavier=sum(x > 0 for x in diff), MinDelta_t=min(diff),
                MedianDelta_t=median(diff), MaxDelta_t=max(diff),
                BothPass=sum(a.fits() and b.fits() for a, b in pairs),
                X1Only=sum(a.fits() and not b.fits() for a, b in pairs),
                X3Only=sum(b.fits() and not a.fits() for a, b in pairs),
                Neither=sum(not a.fits() and not b.fits() for a, b in pairs))


def tables():
    pools = read_designs()
    scenarios = [(1, 1), (1.005, 1), (1.01, 1), (1.05, 1), (1, 1.015),
                 (1.01, 0.99), (0.99, 1.01)]
    yield "selection", [selection(k, p, b, f) for k, p in pools.items() for b, f in scenarios]
    yield "bounds", [stability(k, p) for k, p in pools.items()]
    yield "order", [stage_accounting(k, p, flag) for k, p in pools.items() for flag in (False, True)]
    yield "rejections", [rejection_labels(k, p) for k, p in pools.items()]
    yield "forms", [form_pairs(k, pools[k]) for k in ("Original", "FixedTest")] + [
        form_pairs("AllOriginal", pools["Original"] + pools["FixedTest"])]


def main():
    if len(sys.argv) > 2:
        raise SystemExit("Usage: python -B structural_diagnostics.py [new_directory]")
    write = len(sys.argv) == 2
    dest = Path(sys.argv[1]) if write else HERE / "Results"
    if write:
        dest.mkdir(parents=True, exist_ok=False)
    for name, rows in tables():
        output = StringIO()
        writer = csv.DictWriter(output, fieldnames=tuple(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, ".12g") if isinstance(v, float) else v
                             for k, v in row.items()})
        path = dest / (name + ".csv")
        if write:
            path.write_bytes(output.getvalue().encode("utf-8"))
        else:
            require(path.read_text(encoding="utf-8") == output.getvalue(),
                    "Archived values differ for " + path.name)
        print("Wrote" if write else "Verified", path.name, len(rows), "rows")


if __name__ == "__main__":
    main()
