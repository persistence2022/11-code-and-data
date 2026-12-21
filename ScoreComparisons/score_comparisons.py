import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

PARSER = argparse.ArgumentParser()
PARSER.add_argument("destination", type=Path)
PARSER.add_argument("--data", type=Path, default=Path(__file__).resolve().parents[1])
ARGS = PARSER.parse_args()
ROOT = ARGS.data.resolve()
OUTPUT = ARGS.destination.resolve()
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "Robustness"))
import robustness
from design_diagnostics import replay

np = robustness.np
b = robustness.b
CAP = 120
INITIAL = 12
THRESHOLD = 1.0 + 1e-10
SEEDS = 64
RESAMPLES = np.random.Generator(np.random.PCG64(99917)).integers(SEEDS, size=(10000, SEEDS))
SCORES = ("Fraction", "Count", "CountOverNine", "PlatesTogether", "ThreeGroups")
CHECKS = ("GrossNormalStress", "CHS_Dt", "PhysicalFullSpanSlenderness", "ConditionalSLS",
          "FrequencyGap", "FrequencyFirst", "ElasticBuckling10OverEta", "FatigueLeg",
          "FatigueBrace", "FatigueCrossbar", "FlangeBolt", "FlangePlateBending",
          "FlangePlateShear", "GussetBolt", "GussetCentralPlate", "GussetCoverPlates")


def records(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def save(name, columns, rows):
    b.write(OUTPUT, name + ".csv", columns.split(), rows)


def screen_records():
    checks = defaultdict(dict)
    for rec in records("Records/ScreenRatios.csv"):
        name = rec["Name"]
        design = rec["Design"]
        assert name in CHECKS and name not in checks[design]
        checks[design][name] = (int(rec["SourceStage"]), bool(int(rec["Applicable"])),
                                float(rec["ExactRatio"]))
    for rec in records("Results/MatchedDesign/candidates.csv"):
        block = checks[rec["Design"]]
        assert len(block) == len(CHECKS)
        failures = [st for st, active, value in block.values() if active and value > THRESHOLD]
        assert (0 not in failures) == bool(int(rec["Eligible"]))
        assert (not failures) == bool(int(rec["Feasible"]))
    return checks


def labels(oracle, i):
    for stage, mask in enumerate(oracle.masks, start=1):
        ids = np.flatnonzero(mask[i])
        ratios = oracle.r[i, ids]
        assert np.all(np.isfinite(ratios))
        violated = set(ids[ratios > THRESHOLD])
        if violated:
            k, n = len(violated), len(ids)
            score = merged = grouped = k / n
            if stage == 2:
                assert {14, 15} <= set(ids)
                merged = (k - int({14, 15} <= violated)) / (n - 1)
                blocks = (set(range(7, 10)), set(range(10, 13)), set(range(13, 16)))
                assert all(group.intersection(ids) for group in blocks)
                grouped = sum(bool(group & violated) for group in blocks) / 3
            return stage, k, n, score, k, k / 9, merged, grouped
    return (0,) * (3 + len(SCORES))


def contrast(key, left, right, outcomes, paired):
    difference = outcomes[left][:, 4] - outcomes[right][:, 4]
    bounds = np.quantile(difference[RESAMPLES].mean(axis=1), [0.025, 0.975])
    paired.append((*key, left, right, difference.mean(), *bounds, sum(difference < 0),
                   sum(difference == 0), sum(difference > 0)))


def compare(task, bolt, checks, tables):
    rows, ind, mass, data, kernel, starts, histories = robustness.inputs(task)
    oracle = b.Oracle(data, ind)
    assert len(starts) == SEEDS
    for i, row in enumerate(rows):
        info = [checks[row["Design"]][name] for name in CHECKS]
        stage, mask, values = zip(*info)
        assert np.array_equal(oracle.stage, stage)
        assert np.array_equal(oracle.ap[i], mask)
        assert np.allclose(oracle.r[i, oracle.ap[i]], np.array(values)[oracle.ap[i]],
                           atol=1e-12, rtol=1e-12)
    oracle.r[:, 10] *= bolt
    observations = [labels(oracle, i) for i in range(len(mass))]
    for i, item in enumerate(observations):
        assert (item[0] == 0, item[3]) == oracle.query(i, "Fraction")
        tables["scores"].append((task, bolt, rows[i]["Design"], *item))
    stage = np.asarray([item[0] for item in observations])
    ok = stage == 0
    best = int(np.flatnonzero(ok)[0])
    assert sum(abs(mass - mass[best]) <= b.TOL) == 1
    if bolt == 1:
        assert np.array_equal(ok, [int(rec["Feasible"]) for rec in rows])
    eligible = [rec for rec, passed in zip(rows, ok) if passed]
    families = Counter(rec["Family"] for rec in eligible)
    subset = [7, 10, 14, 15]
    missed = ~ok & ~np.any(oracle.ap[:, subset] & (oracle.r[:, subset] > THRESHOLD), axis=1)
    tables["composition"].append((task, bolt, len(rows), sum(ok), len(families),
                                  max(families.values()), rows[best]["Design"], mass[best] / 1000,
                                  best + 1, *[sum(stage == s) for s in (1, 2, 3)], sum(missed),
                                  *[sum(obs[0] == 2 and obs[2] == n for obs in observations)
                                    for n in (8, 9)]))
    outcomes = {}
    count_paths = {}
    for policy in (*SCORES, *(("Rescore", "Reset", "Mixed") if bolt == 1 else ())):
        if policy in SCORES:
            offset = SCORES.index(policy) + 3

            def query(i, target):
                assert target == "Fraction"
                item = labels(oracle, i)
                return item[0] == 0, item[offset]

        values = []
        for seed, initial in sorted(starts.items()):
            if policy in SCORES:
                path = robustness.select(mass, kernel, query, initial, "Fraction", 1.0)
                if bolt == 1 and policy == "Fraction":
                    assert path.tolist() == histories[seed, "Fraction"]
            else:
                path = np.array(replay(mass, kernel, oracle.query, initial, policy))
                ref = histories[seed, "BinaryToFraction"]
                first = int(np.flatnonzero(ok[ref])[0])
                assert path[:first + 1].tolist() == ref[:first + 1]
                if policy == "Rescore":
                    assert path.tolist() == ref
            assert np.array_equal(path[:INITIAL], initial)
            if policy == "Count":
                count_paths[seed] = path
            elif policy == "CountOverNine":
                prior = count_paths[seed]
                same = np.array_equal(path, prior)
                if same:
                    details = ("", "", "")
                else:
                    k = next(j for j, (u, v) in enumerate(zip(prior, path)) if u != v)
                    values_before = np.array([observations[i][4] for i in path[:k]])
                    sd = values_before.std(ddof=1)
                    details = (k + 1, sd, sd / 9)
                tables["scaling"].append((task, bolt, seed, int(same), *details))
            stats = b.evaluate(path, CAP, mass, ok, best)
            values.append(stats)
            indices = " ".join(map(str, ind[path] + 1))
            tables["runs"].append((task, bolt, policy, seed, *stats, indices))
        outcome = np.asarray(values)
        outcomes[policy] = outcome
        tables["summary"].append((task, bolt, policy, SEEDS, int(sum(outcome[:, 4] <= 30)),
                                  int(sum(outcome[:, 1])), int(sum(outcome[:, 2])),
                                  *outcome[:, [3, 4, 6]].mean(axis=0)))
    for policy in SCORES[1:]:
        contrast((task, bolt), policy, "Fraction", outcomes, tables["paired"])
    contrast((task, bolt), "CountOverNine", "Count", outcomes, tables["paired"])
    if bolt == 1:
        contrast((task, bolt), "Rescore", "Reset", outcomes, tables["paired"])
        contrast((task, bolt), "Rescore", "Mixed", outcomes, tables["paired"])


def timing():
    methods = ("UpdatedARD", "FrozenARD")
    curves = defaultdict(list)
    for rec in records("Records/FigureData/h2_all_completed_curves.csv"):
        if rec["Method"] in methods:
            curves[int(rec["Seed"]), rec["Method"]].append(rec)
    source = {(int(rec["Seed"]), rec["Method"]): rec
              for rec in records("Results/Discovery/discovery_by_seed.csv")
              if rec["Task"] == "Original" and rec["Method"] in methods}
    pairs = []
    for seed in range(83001, 83021):
        parts = []
        for method in methods:
            key = seed, method
            hits = sorted(curves[key], key=lambda r: int(r["CompletedQuery"]))
            assert [int(r["CompletedQuery"]) for r in hits] == list(range(1, CAP + 1))
            seconds = np.array([float(r["OriginalQueryEquivalent_s"]) for r in hits])
            assert np.all(np.diff(seconds) > 0) and seconds[0] > 0
            losses = np.r_[1., [float(r["Loss"]) for r in hits]]
            stop = np.searchsorted(seconds, 1800., side="right")
            primary = losses[stop]
            durations = np.diff(np.clip(np.r_[0., seconds, 2700.], 0., 2700.))
            total = durations @ losses / 2700.
            first = next(i for i, r in enumerate(hits) if r["HasFeasible"] == "True")
            waiting = min(seconds[first], 2700.) / 2700.
            assert first + 1 == int(source[key]["FirstFeasible"])
            assert abs(total - float(source[key]["LossArea2700"])) < 1e-10
            assert abs(primary - float(source[key]["Loss1800"])) < 1e-10
            parts.append(np.array([total, waiting, total - waiting, primary]))
        pairs.append((seed, *(parts[0] - parts[1])))
    fields = "AreaDifference WaitDifference LaterDifference Loss1800Difference"
    save("time_pairs", "Seed " + fields, pairs)
    all_pairs = np.asarray(pairs)
    sensitivity = []
    for omit in [None, *range(83001, 83021)]:
        retained = all_pairs if omit is None else all_pairs[all_pairs[:, 0] != omit]
        means = retained[:, 1:].mean(axis=0)
        sensitivity.append((omit or "None", len(retained), *means, means[1] / means[0]))
    save("time_sensitivity", "OmittedSeed Pairs " + fields + " WaitShare", sensitivity)


def main():
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    if not (ROOT / "Results" / "MatchedDesign" / "candidates.csv").is_file():
        raise SystemExit("Specify the Data and Code folder with --data.")
    OUTPUT.mkdir(exist_ok=False, parents=True)
    checks = screen_records()
    tables = defaultdict(list)
    for task in robustness.TASKS:
        compare(task, 1., checks, tables)
    compare("Original", 1.05, checks, tables)
    fields = "Task BoltRatioMultiplier "
    save("scores", fields + "Design FailedStage Violations FailedStageApplicable " + " ".join(SCORES),
         tables["scores"])
    save("composition", fields + "Eligible Feasible FeasibleFamilies LargestFeasibleFamily "
         "Minimum Mass_t Mandatory Fail1 Fail2 Fail3 FourCheckFalsePasses Fail2With8 Fail2With9",
         tables["composition"])
    save("scaling", fields + "Seed SameOrder FirstDifferentQuery SDCount SDCountOverNine",
         tables["scaling"])
    save("runs", fields + "Policy Seed " + " ".join(b.NAMES) + " Indices", tables["runs"])
    save("summary", fields + "Policy Starts HitsBy30 HitsBy120 Certificates MeanFirstPass "
         "MeanCappedFirstOptimum MeanArea", tables["summary"])
    save("paired", fields + "Left Right Difference Lower95 Upper95 Earlier Tied Later",
         tables["paired"])
    timing()


if __name__ == "__main__":
    main()
