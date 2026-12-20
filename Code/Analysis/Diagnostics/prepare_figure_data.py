                                                                               
from pathlib import Path
import sys,csv,json,hashlib,math
from datetime import datetime,timezone
sys.dont_write_bytecode=True
R=Path(__file__).resolve().parents[3];A=R/'Code/Analysis';DATA=R/'Data/Analysis';RESULTS=R/'Results/Analysis';VER=R/'Verification/Analysis'
sys.path.insert(0,str(A/'Audit'));sys.path.insert(0,str(A))
from verify_analysis import verify
verify(R)

import numpy as np
from matv5_numeric import load,vector,rows
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def tab(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
def ar(x):return np.array(rows(x),float)
def ve(x):return np.array(vector(x),float)
def write(name,data):
 with (O/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
import argparse
ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--audit',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();D=Path(args.input).resolve();O=Path(args.output).resolve()
assert not O.exists();gate=json.loads((Path(args.audit)).read_text());assert gate['Pass']
prep=DATA/'Prepared';C=load(prep/'catalogue/catalogue.mat',['C'])['C'];v=load(prep/'vault/sealed_vault.mat',['truth','stageCosts']);cost=ar(v['stageCosts']);truth=ar(v['truth']);app=ar(C['Applicable']).astype(bool);search=ve(C['DiscoveryMask']).astype(bool);mass=ve(C['Mass'])
pr=tab(prep/'catalogue/input_provenance.csv');fam=np.array([r['Family'] for r in pr]);top=np.array([r['Topology'] for r in pr]);pack=np.array([r['Package'] for r in pr]);median=cost.copy()
for f in sorted(set(fam)):
 for t in sorted(set(top)):
  use=(fam==f)&(top==t);assert use.sum()==4;median[use]=np.median(cost[use],axis=0)
opt=mass[search&np.all((truth<=1+1e-10)|~app,axis=1)].min();oldprep=float(ve(C['Preparation_s'])[0]);newprep=median[search,0].sum()+float(ve(C['PreparationFeatures_s'])[0]);curves=[]
for method in ['Mass','Random','FrozenARD','UpdatedARD','UpdatedGeometry']:
 for seed in range(83001,83021):
  st=load(RESULTS/f'Search/trajectories/{method}_{seed}.mat',['state'])['state'];ids=ve(st['IDs']).astype(int)-1;paid=ar(st['StageCosts_s']);sel=ve(st['SelectorElapsed_s']);best=ve(st['BestMass_kg']);orig=ve(st['CumulativeQueryEquivalent_s']);re=newprep+np.cumsum(np.where(paid[:,1:]>0,median[ids,1:],0).sum(axis=1)+sel)
  for k,i in enumerate(ids):curves.append({'Method':method,'Seed':seed,'CompletedQuery':k+1,'ID':pr[i]['ID'],'OriginalQueryEquivalent_s':orig[k],'RepricedQueryEquivalent_s':re[k],'BestVerifiedMass_kg':best[k],'Loss':max(0,1-opt/best[k]) if np.isfinite(best[k]) else 1,'HasFeasible':bool(np.isfinite(best[k])),'SelectorElapsed_s':sel[k]})
cells=tab(D/'h3_saved_prediction_cells.csv');candidate=tab(D/'h3_candidate_metrics.csv');contrib=[];reasons=[];counts=[]
for b in ['4','6','8']:
 allscreens=sorted(set(r['Screen'] for r in cells));a=[r for r in cells if r['AdaptationFamilies']==b and r['Mode']=='target_only'];z=[r for r in cells if r['AdaptationFamilies']==b and r['Mode']=='source_and_target'];assert len(a)==len(z)==1856
 for sc in allscreens:
  aa=[r for r in a if r['Screen']==sc];zz=[r for r in z if r['Screen']==sc];assert len(aa)==len(zz)
  ac=[r for r in aa if r['TrueCritical']=='True'];zc=[r for r in zz if r['TrueCritical']=='True'];assert len(ac)==len(zc)
  contrib.append({'AdaptationFamilies':b,'TargetCandidates':int(b)*8,'Screen':sc,'ApplicablePredictedCells':len(aa),'AllPredictedCells':1856,'TrueControllingCandidates':len(ac),'TestCandidates':128,
   'OverallMAEReductionContribution':(sum(float(r['AbsoluteError']) for r in aa)-sum(float(r['AbsoluteError']) for r in zz))/1856,
   'CriticalMAEReductionContribution':(sum(float(r['AbsoluteError']) for r in ac)-sum(float(r['AbsoluteError']) for r in zc))/128})
 for tr in [r for r in tab(D/'h3_classification_transitions.csv') if r['AdaptationFamilies']==b]:
  id=tr['ID'];aa=[r for r in a if r['ID']==id];zz=[r for r in z if r['ID']==id]
  if tr['TargetOnlyPredictedFeasible']==tr['PooledPredictedFeasible']:continue
  reasons.append({**tr,'TargetOnlyPositiveLatentScreens':'|'.join(r['Screen'] for r in aa if float(r['LatentMean'])>0),'PooledPositiveLatentScreens':'|'.join(r['Screen'] for r in zz if float(r['LatentMean'])>0),
   'TrueControllingScreen':next(r['CriticalScreen'] for r in candidate if r['AdaptationFamilies']==b and r['ID']==id and r['Mode']=='target_only')})
 for truthval in ['True','False']:
  for p in ['True','False']:
   for q in ['True','False']:
    rr=[r for r in tab(D/'h3_classification_transitions.csv') if r['AdaptationFamilies']==b and r['Truth']==truthval]
    counts.append({'AdaptationFamilies':b,'TrueFeasible':truthval,'TargetOnlyPredictedFeasible':p,'PooledPredictedFeasible':q,'Count':sum(r['TargetOnlyPredictedFeasible']==p and r['PooledPredictedFeasible']==q for r in rr),'TruthStratumN':len(rr)})
packagecost=[]
for scope,mask in [('all48',np.ones(len(pr),bool)),('search32',search)]:
 for p in ['B00','B10','B01','B11']:
  use=mask&(pack==p)
  for j in range(4):packagecost.append({'Scope':scope,'Package':p,'Stage':j,'Candidates':int(sum(use)),'MeanStoredElapsed_s':cost[use,j].mean(),'MedianStoredElapsed_s':np.median(cost[use,j]),'Interpretation':'Package order is fixed; these are observed timings, not causal order effects.'})
O.mkdir();tables={'h2_all_completed_curves.csv':curves,'h3_screen_error_contributions.csv':contrib,'h3_classification_changed_candidates.csv':reasons,'h3_classification_transition_counts.csv':counts,'stage_cost_by_package.csv':packagecost}
for n,data in tables.items():write(n,data)
report={'Pass':True,'Exploratory':True,'NewFits':0,'NewFESolves':0,'ReferenceFilesWritten':0,'CreatedUTC':datetime.now(timezone.utc).isoformat(),'SourceSHA256':sha(Path(__file__)),'DiagnosticReportSHA256':sha(D/'run_report.json'),'IndependentAuditSHA256':sha(Path(args.audit)),
 'OriginalPreparation_s':oldprep,'RepricedPreparation_s':newprep,'Outputs':[{'Path':str(O/n),'SHA256':sha(O/n),'Rows':len(v)} for n,v in tables.items()]}
(O/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
