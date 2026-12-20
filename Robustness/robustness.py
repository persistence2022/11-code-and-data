import csv
import math
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "BudgetBenchmarks"))
import benchmark as b

np = b.np
CAP = 120
SECONDS = (300, 600, 900, 1200)
BETAS = (1., .25, .5, 2., 4.)
PHASES = {
    "Binary": ("Binary", "Binary"),
    "Fraction": ("Fraction", "Fraction"),
    "BinaryToFraction": ("Binary", "Fraction"),
    "FractionToBinary": ("Fraction", "Binary"),
    "Probit": ("Probit", "Probit"),
}
BASELINES = ("Mass", "UpdatedARD", "DPOF")
TASKS = ("Original", "NewFamilies", "FixedTest")


class Probit:
    def __init__(self, K):
        self.K = K
        self.W = np.empty((CAP, len(K)))
        self.var = K.diagonal().copy()
        self.mu = np.zeros(len(K))
        self.n = 0

    def update(self, i, reject):
        y = 1 if reject else -1
        s = math.sqrt(1. + self.var[i])
        z = y * self.mu[i] / s
        h = math.sqrt(2 / math.pi) * math.exp(-z * z / 2) / math.erfc(-z / math.sqrt(2))
        n = self.n
        col = self.K[i] - self.W[:n, i] @ self.W[:n]
        assert abs(col[i] - self.var[i]) < 1e-10
        self.mu += (y * h / s) * col
        w = self.W[n]
        w[:] = (math.sqrt(h * (z + h)) / s) * col
        self.var -= w * w
        self.n += 1

    def score(self, active):
        return self.mu[active] - np.sqrt(np.maximum(self.var[active], 1e-10))


def check_probit(K, outcomes):
    k = K[:len(outcomes), :len(outcomes)]
    a = Probit(k)
    m, cov = np.zeros(len(k)), k.copy()
    for j, reject in enumerate(outcomes):
        a.update(j, reject)
        sign = 1 if reject else -1
        s = math.sqrt(1 + cov[j, j])
        z = sign * m[j] / s
        r = math.exp(-z * z / 2) / (math.sqrt(2 * math.pi) * (.5 + .5 * math.erf(z / math.sqrt(2))))
        u = sign * cov[:, j] / s
        m += r * u
        cov -= (z + r) * r * np.outer(u, u)
        assert np.allclose(a.mu, m, rtol=0, atol=1e-10)
        assert np.allclose(cov, k - a.W[:a.n].T @ a.W[:a.n], rtol=0, atol=1e-10)
        assert np.allclose(a.var, np.diag(cov), rtol=0, atol=1e-10)


def select(m, K, ask, start, policy, beta):
    first, second = PHASES[policy]
    models = {p: Probit(K) if p == "Probit" else b.Scalar(K, CAP)
              for p in dict.fromkeys((first, second))}
    active = np.arange(len(m))
    incumbent = math.inf
    ids = []
    for step in range(CAP):
        if not len(active):
            break
        if step < len(start):
            i = start[step]
        else:
            model = models[first if math.isinf(incumbent) else second]
            lcb = model.score(active) + (1. - beta) * np.sqrt(np.maximum(model.var[active], 1e-10))
            i = active[lcb.argmin()]
        assert i in active
        ids.append(i)
        passed, fraction = ask(i, "Fraction" if "Fraction" in models else "Binary")
        if passed:
            incumbent = min(incumbent, m[i])
        for key, gp in models.items():
            gp.update(i, fraction if key == "Fraction" else float(not passed))
        active = active[active != i]
        if step + 1 >= len(start):
            active = active[m[active] < incumbent - b.TOL]
    return np.asarray(ids)


def read_csv(path):
    with (BASE / path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def inputs(task):
    rows = [r for r in b.read("MatchedDesign/candidates.csv") if r["Set"] == task and int(r["Eligible"])]
    rows.sort(key=lambda r: (float(r["Mass_kg"]), r["Design"]))
    ind = np.array([int(r["Index"]) - 1 for r in rows])
    lookup = {j + 1: i for i, j in enumerate(ind)}
    mass = np.asarray([float(r["Mass_kg"]) for r in rows])
    mat = ("Original" if task == "FixedTest" else task) + ".mat"
    data = b.matv5_numeric.load(BASE / "Results" / "DecisionData" / mat)
    X = np.array(data["C"]["FAugmented"].rows())[ind]
    K = b.covariance(X, np.array([r['Form'] for r in rows]))
    assert len(lookup) == len(ind) and X.shape == (len(ind), 49)
    check_probit(K, [1, 1, 0, 1, 0, 1, 1, 0, 0, 1, 0, 1])
    histories = {}
    starts = {}
    for r in read_csv("FeedbackPhase/runs.csv"):
        if r["Task"] == task:
            seed = int(r["Seed"])
            ix = [lookup[int(i)] for i in r["Indices"].split()]
            assert starts.setdefault(seed, ix[:12]) == ix[:12]
            histories[seed, r["Policy"]] = ix
    if task != "FixedTest":
        for r in b.read("CertificatePolicy/order.csv"):
            if r["Task"] == task and int(r["Cap"]) == CAP and r["Method"] in BASELINES:
                ix = [lookup[int(i)] for i in r["Indices"].split()]
                seed = int(r["Seed"])
                assert starts[seed] == ix[:12]
                histories[seed, r["Method"]] = ix
    assert len(starts) == 64 and all(len(set(s)) == 12 for s in starts.values())
    return rows, ind, mass, data, K, starts, histories


def stage_times(data, ind, oracle):
    s = np.array(data["S"]["stageCosts"].rows())[ind, 1:]
    assert np.all((s > 0) & np.isfinite(s))
    t = np.zeros(len(ind))
    live = np.ones(len(ind), bool)
    for j, mask in enumerate(oracle.masks):
        t[live] += s[live, j]
        live &= ~np.any(mask & (oracle.r > 1 + 1e-10), axis=1)
    return t


def timed(ids, mass, ok, best, costs):
    cost = np.cumsum(costs[ids])
    masses = np.where(ok[ids], mass[ids], np.inf)
    losses = 1 - mass[best] / np.minimum.accumulate(np.r_[np.inf, masses])
    for cap in SECONDS:
        n = int(np.searchsorted(cost, cap, side="right"))
        ix = ids[:n]
        passing = np.flatnonzero(ok[ix])
        hit = np.flatnonzero(ix == best)
        a = cost[passing[0]] if len(passing) else cap
        d = cost[hit[0]] if len(hit) else cap
        cert = int(np.count_nonzero(ix <= best) == best + 1)
        exhausted = int(n == CAP and not cert and cost[-1] < cap)
        durations = np.diff(np.r_[0., cost[:n], cap])
        area = durations @ losses[:n + 1] / cap
        assert 0 <= area <= 1 + 1e-12
        yield cap, (int(bool(len(passing))), len(hit), cert, a, d, n, area, exhausted)


def conditions(task):
    for row in read_csv("StructuralDiagnostics/Results/selection.csv"):
        if row["Set"] != task:
            continue
        bolt = float(row["BoltRatioMultiplier"])
        leg = float(row["LegReferenceMultiplier"])
        for beta in (BETAS if (bolt, leg) == (1., 1.) else (1.,)):
            yield beta, bolt, leg, row


def summarize(key, groups, idx, metrics, summary, paired):
    for name, x in groups.items():
        assert x.shape == (64, len(metrics))
        row = x.mean(axis=0)
        row[:3] = x[:, :3].sum(axis=0)
        if "Exhausted" in metrics:
            row[-1] = x[:, -1].sum()
        summary.append((*key, name, *row))
    for left, right in [("Fraction", k) for k in groups if k != "Fraction"] + [
            ("BinaryToFraction", "Binary"), ("BinaryToFraction", "FractionToBinary"),
            ("Probit", "Binary")]:
        for j, metric in enumerate(metrics):
            if metric == "Exhausted":
                continue
            diff = groups[left][:, j] - groups[right][:, j]
            lo, hi = np.percentile(diff[idx].mean(axis=1), [2.5, 97.5])
            paired.append((*key, left, right, metric, diff.mean(), lo, hi,
                           int(sum(diff < 0)), int(sum(diff == 0)), int(sum(diff > 0))))


TIME_NAMES = ("Passes", "Hits", "Certificates", "FirstPass_s", "FirstOptimum_s", "Completed", "Area", "Exhausted")


def solve(task, runs, summary, pairs, clocks, costs, contrasts):
    rows, ind, mass, data, K, starts, histories = inputs(task)
    idx = np.random.default_rng(97001 if task == "FixedTest" else 96001).integers(64, size=(10000, 64))
    for beta, bolt, leg, row in conditions(task):
        key = (task, beta, bolt, leg)
        nominal = (beta, bolt, leg) == (1., 1., 1.)
        oracle = b.Oracle(data, ind)
        oracle.r[:, 10] *= bolt
        oracle.r[:, 7] /= leg
        ok = np.array([oracle.query(i, "Binary")[0] for i in range(len(rows))])
        best = np.flatnonzero(ok)[0]
        assert rows[best]["Design"] == row["Minimum"] and ok.sum() == int(row["Passes"])
        assert abs(mass[best] / 1000 - float(row["Mass_t"])) < 1e-6
        assert np.count_nonzero(abs(mass[best] - mass) <= b.TOL) == 1
        if nominal:
            assert np.array_equal(ok, [int(r["Feasible"]) for r in rows])
            times = stage_times(data, ind, oracle)
        extra = BASELINES if nominal and task != "FixedTest" else ()
        groups = {}
        by_time = {cap: {} for cap in SECONDS}
        for label in (*PHASES, *extra):
            vals = []
            by_cap = {cap: [] for cap in SECONDS}
            for seed, start in sorted(starts.items()):
                if label in extra:
                    ids = np.asarray(histories[seed, label])
                else:
                    ids = select(mass, K, oracle.query, start, label, beta)
                    if nominal and label != "Probit":
                        assert np.array_equal(ids, histories[seed, label])
                assert np.array_equal(ids[:12], start)
                z = b.evaluate(ids, CAP, mass, ok, best)
                vals.append(z)
                runs.append((*key, label, seed, *z, " ".join(map(str, ind[ids] + 1))))
                if nominal:
                    for cap, rec in timed(ids, mass, ok, best, times):
                        clocks.append((task, cap, label, seed, *rec))
                        by_cap[cap].append(rec)
            groups[label] = np.array(vals)
            if nominal:
                for cap in SECONDS:
                    by_time[cap][label] = np.array(by_cap[cap])
        summarize(key, groups, idx, b.NAMES, summary, pairs)
        if nominal:
            for cap in SECONDS:
                summarize((task, cap), by_time[cap], idx, TIME_NAMES, costs, contrasts)
        print(*key, flush=True)


def run(dest):
    dest.mkdir(exist_ok=False)
    runs, summary, pairs, clocks, costs, contrasts = [], [], [], [], [], []
    for task in TASKS:
        solve(task, runs, summary, pairs, clocks, costs, contrasts)
    assert len(runs) == (len(TASKS) * (len(BETAS) + 6) * len(PHASES) + 2 * len(BASELINES)) * 64
    assert len(clocks) == len(SECONDS) * (len(TASKS) * len(PHASES) + 2 * len(BASELINES)) * 64
    query = ("Task", "Beta", "BoltRatioMultiplier", "LegReferenceMultiplier")
    clock = ("Task", "Budget_s")
    delta = ("Left", "Right", "Metric", "Difference", "Lower95", "Upper95", "Lower", "Tied", "Higher")
    b.write(dest, "runs.csv", [*query, "Policy", "Seed", *b.NAMES, "Indices"], runs)
    b.write(dest, "summary.csv", [*query, "Policy", *b.NAMES], summary)
    b.write(dest, "paired.csv", [*query, *delta], pairs)
    b.write(dest, "stage_runs.csv", [*clock, "Policy", "Seed", *TIME_NAMES], clocks)
    b.write(dest, "stage_summary.csv", [*clock, "Policy", *TIME_NAMES], costs)
    b.write(dest, "stage_paired.csv", [*clock, *delta], contrasts)


if __name__ == "__main__":
    if len(sys.argv) != 2 or not __debug__:
        raise SystemExit("python -B robustness.py NEW_DIRECTORY")
    run(Path(sys.argv[1]))

