from pathlib import Path
import csv,sys,math
from collections import Counter,defaultdict
from reduce_response import read,write

here=Path(__file__).resolve().parent
data=here.parent if len(sys.argv)<3 else Path(sys.argv[2]).resolve()
out=Path(sys.argv[1]).resolve()
records=here/'Records' if len(sys.argv)<4 else Path(sys.argv[3]).resolve()
limit=1+1e-10
out.mkdir(exist_ok=False,parents=True)
items=read(data/'Results/MatchedDesign/candidates.csv')
designs={r['Design']:r for r in items if int(r['Eligible'])}
R=defaultdict(dict)
for r in read(data/'Records/ScreenRatios.csv'):
    if int(r['Applicable']):R[r['Design']][r['Name']]=float(r['ExactRatio'])
walls={(r['Anchor'],int(r['Offset_mm'])):r for r in read(data/'ConnectionStudy/Results/walls.csv')}
T=read(here/'selection.csv')
assert len(T)==146 and len({t['ID'] for t in T})==146
offgrid=set()
for t in T:
    if int(t['Offset_mm']):
        src=walls[t['Design'],int(t['Offset_mm'])]
        offgrid.add(t['ID'])
        R[t['ID']]={k:float(src[k]) for k in R[t['Design']]}
for r in read(records/'assigned_ratios.csv'):
    v=R[r['ID']]
    assert all(abs(float(r[k])-v[k])<1e-9 for k in v)
alt={}
for r in read(records/'complete_ratios.csv'):
    rid=r['ID']
    assert rid not in alt and rid in R
    src=next(t for t in T if t['ID']==rid)
    ref=walls[src['Design'],int(src['Offset_mm'])] if rid in offgrid else designs[rid]
    assert abs(float(r['Mass_kg'])-float(ref['Mass_kg']))<1e-6
    alt[rid]={k:float(v) for k,v in r.items() if k not in ('ID','Mass_kg') and v!=''}
    assert set(alt[rid])==set(R[rid])
fatigue=['FatigueLeg','FatigueBrace','FatigueCrossbar']
def maxfat(v):
    key=max((k for k in fatigue if k in v),key=v.get)
    return key,v[key]
def adjusted(v,mode):
    v=v.copy()
    if mode=='Leg1015':v['FatigueLeg']/=1.015
    if mode=='Bolt105':v['FlangeBolt']*=1.05
    return v
assert set(alt)=={r['ID'] for r in T} and len(offgrid)==3
paired=[]
for r in T:
    rid=r['ID']
    a,b=R[rid],alt[rid]
    assert all(abs(a[k]-b[k])<1e-9 for k in a if k in fatigue)
    ka=max(a,key=a.get)
    kb=max(b,key=b.get)
    paired.append(dict(ID=rid,AssignedCheck=ka,AssignedRatio=a[ka],CompleteCheck=kb,CompleteRatio=b[kb],
        AssignedPass=int(a[ka]<=limit),CompletePass=int(b[kb]<=limit),
        MaxAbsChange=max(abs(a[k]-b[k]) for k in a),
        CheckChanges=sum((a[k]>limit)!=(b[k]>limit) for k in a)))
write(out/'governing.csv',paired)
S={r['ID']:r for r in read(here/'retained_cases.csv')}
W={r['ID']:float(r['CompleteUnion']) for r in read(records/'retained_ratios.csv')}
assert set(W)==set(S) and not set(W).intersection(alt)
admission=[]
for rid,r in designs.items():
    v=R[rid]
    assert (max(v.values())<=limit)==bool(int(r['Feasible']))
    key,val=maxfat(v)
    method='Fatigue'
    if rid in alt:
        method='Complete'
        key=max(alt[rid],key=alt[rid].get)
        val=alt[rid][key]
    elif val<=limit:
        method='RetainedCase'
        key=S[rid]['Check']
        assert abs(v[key]-float(S[rid]['Ratio']))<1e-10 and v[key]>limit
        val=W[rid]
        assert val>limit
    admission.append(dict(Set=r['Set'],Design=rid,Mass_kg=r['Mass_kg'],Method=method,Check=key,Value=val,
        AssignedPass=r['Feasible'],CompletePass=int(val<=limit)))
assert len(admission)==1236
write(out/'admission.csv',admission)
population=[]
for name in ['Original','FixedTest','NewFamilies']:
    L=[r for r in admission if r['Set']==name]
    stat=Counter(r['Method'] for r in L)
    population.append(dict(Set=name,Eligible=len(L),**stat,AssignedPass=sum(int(r['AssignedPass']) for r in L),
        CompletePass=sum(r['CompletePass'] for r in L),Changes=sum(r['CompletePass']!=int(r['AssignedPass']) for r in L)))
write(out/'population.csv',population)
prefix=[]
poolrows=[]
for name,mode in [('Original','Nominal'),('FixedTest','Nominal'),('NewFamilies','Nominal'),('Original','Bolt105'),('Original','Leg1015')]:
    pool=sorted([r for r in designs.values() if r['Set']==name],key=lambda r:float(r['Mass_kg']))
    incumbent=next(r for r in pool if max(adjusted(R[r['Design']],mode).values())<=limit)
    rows=[]
    for r in pool:
        rid=r['Design']
        if float(r['Mass_kg'])>float(incumbent['Mass_kg'])+1e-6:break
        key,val=maxfat(adjusted(R[rid],mode))
        method='Fatigue'
        if val<=limit:
            method='Complete'
            v=adjusted(alt[rid],mode)
            key=max(v,key=v.get)
            val=v[key]
        rows.append(dict(Set=name,Condition=mode,Design=rid,Mass_kg=r['Mass_kg'],Method=method,Check=key,Value=val,Pass=int(val<=limit)))
    assert rows[-1]['Design']==incumbent['Design'] and rows[-1]['Pass']==1
    winner=next(z for z in rows if z['Pass'])
    prefix.extend(rows)
    nf=sum(z['Method']=='Fatigue' for z in rows)
    poolrows.append(dict(Set=name,Condition=mode,Prefix=len(rows),ExcludedByFatigue=nf,Complete=len(rows)-nf,
        AssignedMinimum=incumbent['Design'],CompleteMinimum=winner['Design'],Mass_kg=winner['Mass_kg'],
        Governing=winner['Check'],Ratio=winner['Value'],SmallestRejectionRatio=min(z['Value'] for z in rows if not z['Pass'])))
write(out/'prefix.csv',prefix)
write(out/'minima.csv',poolrows)
wind=read(records/'wind.csv')
panels=read(records/'panels.csv')
deltas=[]
for w in wind:
    if w['Union']!='Assigned':continue
    u,=[a for a in wind if a['ID']==w['ID'] and a['Azimuth_deg']==w['Azimuth_deg'] and a['Union']=='Complete']
    row=dict(ID=w['ID'],Azimuth_deg=w['Azimuth_deg'])
    for a in (w,u):
        g=[q for q in panels if q['ID']==a['ID'] and q['Angle_deg']==a['Azimuth_deg'] and q['Union']==a['Union']]
        for x,y in [('ProjectedUnionArea_m2','LatticeArea_m2'),('CharacteristicForce_N','LatticeForce_N')]:
            assert math.isclose(sum(float(q[x]) for q in g),float(a[y]),rel_tol=1e-10)
    for key in ['LatticeArea_m2','LatticeForce_N','AddedWindForce_N','AddedWindMoment_Nm']:
        row[key.split('_')[0]+'Pct']=100*(float(u[key])/float(w[key])-1)
    deltas.append(row)
write(out/'wind_change.csv',deltas)
geometry={(r['Family'],r['Topology'],int(r['Angle_deg']),int(r['Panel'])):r for r in read(data/'ProjectionGeometry/Results/panels.csv')}
meta={r['ID']:r['Design'] for r in T}
pairs=[]
for p in panels:
    family,form,_=meta[p['ID']].split('_')
    g=geometry[(family,form,int(p['Angle_deg']),int(p['Panel']))]
    a=float(p['ProjectedUnionArea_m2'])
    b=float(g['PanelOnly_m2' if p['Union']=='Assigned' else 'FullUnion_m2'])
    pairs.append(dict(ID=p['ID'],Union=p['Union'],Azimuth_deg=p['Angle_deg'],Panel=p['Panel'],Polygon_m2=a,SectionIntegral_m2=b,Difference_m2=a-b))
assert len(pairs)==580
write(out/'area_comparison.csv',pairs)
