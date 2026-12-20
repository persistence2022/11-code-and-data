                                                                                 
from pathlib import Path
import sys,csv,json,hashlib,math
from datetime import datetime,timezone
sys.dont_write_bytecode=True
R=Path(__file__).resolve().parents[3];A=R/'Code/Analysis';DATA=R/'Data/Analysis';RESULTS=R/'Results/Analysis';VER=R/'Verification/Analysis'
sys.path.insert(0,str(A/'Audit'));sys.path.insert(0,str(A))
from verify_analysis import verify
verify(R)

import argparse
ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();D=Path(args.input).resolve();O=Path(args.output).resolve();assert not O.exists()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
checks=[]
def equal(label,a,b):
 a=float(a);b=float(b);ok=(math.isnan(a) and math.isnan(b)) or abs(a-b)<=2e-12*max(1,abs(a),abs(b))
 checks.append({'Check':label,'Pass':ok,'Actual':None if math.isnan(a) else a,'Expected':None if math.isnan(b) else b})
 assert ok,(label,a,b)
cand=rows(D/'h3_candidate_metrics.csv');cells=rows(D/'h3_saved_prediction_cells.csv');fam=rows(D/'h3_family_metrics.csv')
T=RESULTS/'Transfer';bindings=[D/'run_report.json',T/'metrics.csv',T/'family_metrics.csv']
for accepted in rows(T/'metrics.csv'):
 mode=accepted['Mode'];b=accepted['AdaptationFamilies'];z=[r for r in cand if r['Mode']==mode and r['AdaptationFamilies']==b]
 x=[r for r in cells if r['Mode']==mode and r['AdaptationFamilies']==b]
 equal(f'{mode}/{b}/RatioMAE',sum(float(r['AbsoluteError']) for r in x)/len(x),accepted['RatioMAE'])
 equal(f'{mode}/{b}/CriticalRatioMAE',sum(float(r['CriticalRatioMAE']) for r in z)/len(z),accepted['CriticalRatioMAE'])
 equal(f'{mode}/{b}/Coverage95',sum(r['Coverage95']=='True' for r in x)/len(x),accepted['Coverage95'])
 for name,pred,truth in [('TP',True,True),('FP',True,False),('FN',False,True),('TN',False,False)]:
  equal(f'{mode}/{b}/{name}',sum((r['PredictedFeasible']=='True')==pred and (r['TrueFeasible']=='True')==truth for r in z),accepted[name])
                                                                               
 contract=rows(DATA/'screen_contract.csv')
 sp=T/f'{mode}_adapt{int(b):02d}_screens.csv';bindings.append(sp)
 for r in rows(sp):
  j=int(r['ScreenIndex'])-1
  if int(contract[j]['SourceStage'])==0:continue
  xx=[v for v in x if v['Screen']==contract[j]['Name']]
  if not xx:continue
  equal(f'{mode}/{b}/screen{j+1}/MAE',sum(float(v['AbsoluteError']) for v in xx)/len(xx),r['RatioMAE'])
  equal(f'{mode}/{b}/screen{j+1}/Coverage',sum(v['Coverage95']=='True' for v in xx)/len(xx),r['Coverage95'])
for a in rows(T/'family_metrics.csv'):
 z=next(r for r in fam if all(r[k]==a[k] for k in ['Mode','AdaptationFamilies','Family']))
 for k in ['RatioMAE','CriticalRatioMAE','Coverage95']:equal('/'.join([a['Mode'],a['AdaptationFamilies'],a['Family'],k]),z[k],a[k])
                                                                  
for r in rows(D/'h2_endpoint_decomposition.csv'):
 equal('/'.join([r['Pricing'],r['Method'],r['Seed'],r['Budget_s'],'AreaPartition']),float(r['WaitAreaNormalized'])+float(r['QualityAreaNormalized']),r['AUC'])
O.mkdir();(O/'checks.json').write_text(json.dumps(checks,indent=2)+'\n')
report={'Pass':True,'Checks':len(checks),'Scope':'Independent reconciliation of exploratory decomposition/prediction outputs with accepted reference tables; no new scientific support criterion.',
 'Exploratory':True,'ReferenceFilesWritten':0,'NewModelFits':0,'NewFESolves':0,'CreatedUTC':datetime.now(timezone.utc).isoformat(),
 'SourceSHA256':sha(Path(__file__)),'DiagnosticReportSHA256':sha(D/'run_report.json'),'ChecksSHA256':sha(O/'checks.json'),
 'Bindings':[{'Path':str(p),'SHA256':sha(p)} for p in bindings]}
(O/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k!='Bindings'},indent=2))
