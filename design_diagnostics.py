import csv
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'BudgetBenchmarks'))
from benchmark import STARTS, TOL, Oracle, Scalar, covariance, matv5_numeric, np, write
from ConnectionStudy.interpret import interpret

CAP = 120
INITIAL = 12
VARIANTS = ('Rescore', 'Mixed', 'Reset')


def records(name):
    with (ROOT / name).open(encoding='utf-8-sig', newline='') as stream:
        yield from csv.DictReader(stream)


def wall_schedules(dest):
    sections = {d['id']: d['sections']['leg'] for name in ('TowerDesigns', 'NewDesigns')
                for d in json.loads((ROOT / 'Records' / (name + '.json')).read_bytes())}
    rows = []
    for row in interpret(ROOT / 'ConnectionStudy' / 'Results'):
        delta, anchor = row['Offset_mm'], row['Anchor']
        thickness = [round(1000*t) for _, t in sections[anchor]]
        assert all(abs(1000*t - v) < 1e-8 for (_, t), v in zip(sections[anchor], thickness))
        assert thickness == sorted(thickness, reverse=True) and len(set(thickness)) == 3
        schedule = [v + delta for v in dict.fromkeys(thickness)]
        pairs = list(zip(schedule, (32, 28, 24)))
        low = max([Fraction(9, 10)] + [Fraction(2*t-1, 2*b) for t, b in pairs])
        upper = min(Fraction(2*t+1, 2*b) for t, b in pairs)
        in_range = low <= Fraction(5, 4) and low < upper
        assert delta or in_range
        rows.append((row['Set'], anchor, delta, *schedule, float(low), float(upper),
                     int(in_range), row['Feasible'], row['Mass_t']))
    write(dest, 'walls.csv', ['Set', 'Anchor', 'Offset_mm', 'Lower_mm', 'Middle_mm',
          'Upper_mm', 'LowerBound', 'OpenUpperBound', 'CommonScale', 'Feasible', 'Mass_t'], rows)


def replay(mass, kernel, query, initial, mode):
    model = Scalar(kernel, CAP)
    active = np.arange(len(mass))
    limit = np.inf
    path, scores = [], []
    for step in range(CAP):
        if not len(active):
            break
        if step < INITIAL:
            i = initial[step]
        elif model.n == 1:
            i = active[np.argmax(np.maximum(model.var[active], 1e-10))]
        else:
            i = active[model.score(active).argmin()]
        assert i in active
        passed, score = query(i, 'Fraction')
        if passed:
            if np.isinf(limit) and mode != 'Mixed':
                model = Scalar(kernel, CAP)
                if mode == 'Rescore':
                    for j, y in zip(path, scores):
                        model.update(j, y)
            limit = min(limit, mass[i] - TOL)
        model.update(i, 1.0 if np.isinf(limit) else score)
        path.append(i)
        scores.append(score)
        active = active[active != i]
        if step + 1 >= INITIAL:
            active = active[mass[active] < limit]
    return path


def selection(dest):
    candidates = [r for r in records('Results/MatchedDesign/candidates.csv')
                  if r['Set'] == 'Original' and int(r['Eligible'])]
    candidates.sort(key=lambda r: (float(r['Mass_kg']), r['Design']))
    ids = np.array([int(r['Index']) for r in candidates])
    lookup = {i: j for j, i in enumerate(ids)}
    mass = np.array([float(r['Mass_kg']) for r in candidates])
    feasible = np.array([int(r['Feasible']) for r in candidates], bool)
    best = int(feasible.argmax())
    assert len(ids) == 728 and feasible[best] and sum(abs(mass - mass[best]) <= TOL) == 1
    data = matv5_numeric.load(ROOT / 'Results' / 'DecisionData' / 'Original.mat')
    X = np.asarray(data['C']['FAugmented'].rows())[ids-1]
    kernel = covariance(X, np.array([r['Form'] for r in candidates]))
    query = Oracle(data, ids-1).query

    def path(row):
        return [lookup[int(i)] for i in row['Indices'].split()]

    reference = {int(r['Seed']): path(r) for r in records('FeedbackPhase/runs.csv')
                 if r['Task'] == 'Original' and r['Policy'] == 'BinaryToFraction'}
    fixed = ('DPOF', 'Fraction', 'Probit', 'Binary')
    factors = ('Beta', 'BoltRatioMultiplier', 'LegReferenceMultiplier')
    stored = {(r['Policy'], int(r['Seed'])): path(r) for r in records('Robustness/Results/runs.csv')
              if r['Task'] == 'Original' and r['Policy'] in fixed and all(float(r[k]) == 1 for k in factors)}
    runs, summary = [], []
    for mode in VARIANTS + fixed:
        hits, indices, gaps = [], [], []
        for seed in STARTS:
            initial = reference[seed][:INITIAL]
            if mode in VARIANTS:
                order = replay(mass, kernel, query, initial, mode)
            else:
                order = stored[mode, seed]
            assert len(order) == CAP and len(set(order)) == CAP and order[:INITIAL] == initial
            if mode == 'Rescore':
                assert order == reference[seed]
            if mode in VARIANTS:
                first = next(k for k, i in enumerate(order) if feasible[i])
                assert order[:first+1] == reference[seed][:first+1]
            index = order.index(best)+1 if best in order else CAP
            hit = int(best in order)
            gap = (min(mass[i] for i in order if feasible[i]) - mass[best]) / 1000
            hits.append(hit)
            indices.append(index)
            gaps.append(gap)
            if mode in VARIANTS:
                runs.append((mode, seed, first+1, hit, index, ' '.join(str(ids[i]) for i in order)))
        summary.append((mode, len(hits), sum(t <= 30 for t in indices), sum(hits),
                        np.mean(indices), np.mean(gaps)))
    write(dest, 'runs.csv', ['Policy', 'Seed', 'FirstPass', 'Hit', 'FirstOptimum', 'Indices'], runs)
    write(dest, 'summary.csv', ['Policy', 'Starts', 'HitsBy30', 'HitsBy120',
          'MeanCappedFirstOptimum', 'MeanExtraMassAt120_t'], summary)


if __name__ == '__main__':
    if len(sys.argv) != 2 or not __debug__:
        raise SystemExit('python -B design_diagnostics.py NEW_DIRECTORY')
    destination = Path(sys.argv[1])
    destination.mkdir(exist_ok=False)
    wall_schedules(destination)
    selection(destination)
