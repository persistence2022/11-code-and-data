from pathlib import Path
from collections import defaultdict
import csv
import json
import math
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TOL = 1e-10
GROUPS = ('Original','FixedTest','NewFamilies')
DELTAS = (-4,-2,0,2,4)


def read(path):
    with path.open(encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream))


def select_anchors():
    base = read(ROOT/'Results/MatchedDesign/candidates.csv')
    ratios = defaultdict(dict)
    for row in read(ROOT/'Records/ScreenRatios.csv'):
        ratios[row['Design']][row['Name']] = float(row['ExactRatio'])
    anchors = {}
    for group in GROUPS:
        subset = [r for r in base if r['Set']==group and int(r['Eligible'])]
        passed = [r for r in subset if int(r['Feasible'])]
        single = [r for r in subset if
                  [k for k,v in ratios[r['Design']].items() if v > 1+TOL] == ['FlangeBolt']]
        def mass(r):
            return float(r['Mass_kg'])
        def distance(r):
            return abs(ratios[r['Design']]['FlangeBolt']-1)
        chosen = [min(passed,key=mass),
                  min((r for r in passed if r['Form']!='X1'),key=mass),
                  min(passed,key=distance),
                  min(single,key=distance),
                  min(single,key=mass)]
        for r in chosen:
            anchors[r['Design']] = r
    assert len(anchors)==13
    return anchors, ratios


def mass_change(d, delta):

    m, h = d['panel_count'], 81.9
    radii = [(17+(d['bottom_diameter_m']-17)*(1-i/m)**d['shape_exponent'])/2
             for i in range(m+1)]
    diff, total = delta/1000, 0.
    for i,(diam,t) in enumerate(d['sections']['leg']):
        length = math.hypot(h/m,radii[i+1]-radii[i])
        total += 4*7850*math.pi*length*diff*(diam-2*t-diff)
    return total


def interpret(path):
    anchors, ratios = select_anchors()
    ds = {d['id']:d for name in ('TowerDesigns','NewDesigns')
          for d in json.loads((ROOT/'Records'/(name+'.json')).read_text(encoding='utf-8-sig'))}
    walls, rings = (read(path/(key+'.csv')) for key in ('walls','rings'))
    cases = [(name,delta) for name in anchors for delta in DELTAS]
    assert len(walls)==len(rings)==len(cases)
    outcomes = []
    for w,r,(name,delta) in zip(walls,rings,cases):
        assert w['Anchor']==r['Anchor']==name
        assert int(w['Offset_mm'])==int(r['Offset_mm'])==delta
        base = anchors[name]
        mass = float(w['Mass_kg'])
        assert abs(mass-float(base['Mass_kg'])-mass_change(ds[name],delta)) < 1e-5
        screen = {k:float(w[k]) for k in ratios[name]}
        assert len(screen)==16 and all(math.isfinite(x) for x in screen.values())
        if delta==0:
            assert max(abs(screen[k]-v) for k,v in ratios[name].items()) < 1e-6
        env, same = float(r['RingEnvelope']), float(r['SameBolt'])
        assert abs(screen['FlangeBolt']-env)<TOL and same<=env+TOL
        assert int(r['EndCasePairs']) == 92*int(w['Flanges'])
        limit = max(screen,key=screen.get)
        rest = max(v for k,v in screen.items() if k!='FlangeBolt')
        outcomes.append(dict(Set=base['Set'],Anchor=name,Offset_mm=delta,
                             Mass_t=mass/1000,MaxCheck=limit,MaxRatio=screen[limit],
                             Feasible=int(screen[limit]<=1+TOL),BaseFeasible=int(base['Feasible']),
                             FlangeBolt=env,SameBolt=same,OtherMax=rest,
                             SameBoltPass=int(max(same,rest)<=1+TOL),
                             EndCasePairs=int(r['EndCasePairs'])))
    return outcomes


def describe(rows):
    print('End and case pairs',sum(r['EndCasePairs'] for r in rows))
    print('Maximum envelope difference',max(r['FlangeBolt']-r['SameBolt'] for r in rows))
    print('Flange classifications changed',
          sum(r['FlangeBolt']>1+TOL and r['SameBolt']<=1+TOL for r in rows))
    print('Overall classifications changed',
          sum(r['Feasible']!=r['SameBoltPass'] for r in rows))
    for d in DELTAS:
        sub = [r for r in rows if r['Offset_mm']==d]
        print('Offset (mm), passes, lost passes, gained passes',d,
              sum(r['Feasible'] for r in sub),
              sum(r['BaseFeasible']>r['Feasible'] for r in sub),
              sum(r['BaseFeasible']<r['Feasible'] for r in sub))
    for g in GROUPS:
        best = min((r for r in rows if r['Set']==g and r['Feasible']),key=lambda r:r['Mass_t'])
        print(g,best['Anchor'],best['Offset_mm'],best['Mass_t'],best['MaxCheck'],best['MaxRatio'])


def write(rows, target):
    target.mkdir()
    with (target/'decisions.csv').open('w',encoding='utf-8',newline='') as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


if __name__=='__main__':
    if len(sys.argv)==1:
        rows = interpret(HERE/'Results')
        describe(rows)
    elif len(sys.argv)==3:
        rows = interpret(Path(sys.argv[1]))
        write(rows,Path(sys.argv[2]))
        describe(rows)
    else:
        sys.exit(__doc__)
