                                                                              
from pathlib import Path
import sys,csv,json,hashlib,math,argparse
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
def ar(a):return np.array(rows(a),float)
def ve(a):return np.array(vector(a),float)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);p=ap.parse_args()
 d=(R/p.input).resolve();o=(R/p.output).resolve();assert d.is_relative_to(R) and o.is_relative_to(R) and not o.exists()
 report=json.loads((d/'run_report.json').read_text(encoding='utf-8-sig'));assert report['Pass'] and report['Fits']==120 and report['Exploratory']
 cp=DATA/'Prepared/catalogue/catalogue.mat';vp=DATA/'Prepared/vault/sealed_vault.mat'
 assert sha(cp)==report['CatalogueSHA256'] and sha(vp)==report['VaultSHA256']
 C=load(cp,['C'])['C'];truth=ar(load(vp,['truth'])['truth']);app=ar(C['Applicable']).astype(bool);stage=ve(C['ScreenStage']);base=ar(C['BaseRatio']);test=np.where(ve(C['TestMask']).astype(bool))[0]
 metrics=tab(d/'metrics.csv');screens=tab(d/'screen_metrics.csv');checks=[];labels={};estimates={}
 def eq(key,a,b,tol=3e-11):
  a=float(a);b=float(b);ok=(math.isnan(a) and math.isnan(b)) or abs(a-b)<=tol*max(1,abs(a),abs(b));checks.append({'Check':key,'Pass':ok,'Error':None if math.isnan(a-b) else abs(a-b)});assert ok,(key,a,b)
 for seed in range(83001,83021):
  tp=RESULTS/f'Search/trajectories/UpdatedARD_{seed}.mat';teacher=load(tp,['state'])['state']
  for q in [12,48,120]:
   oldids=ve(teacher['IDs']).astype(int)[:q]-1;oldy=ar(teacher['Y'])[:q];oldy[:,stage==0]=np.nan
   for mode in ['shared_basic37','shared_plus_derived49']:
    stem=f'{mode}_{seed}_q{q}';pred=load(d/f'predictions/{stem}.mat',['prediction'])['prediction'];ids=ve(pred['TrainingIDs']).astype(int)-1;ti=ve(pred['TestIDs']).astype(int)-1;y=ar(pred['TrainingY'])
    assert np.array_equal(ids,oldids) and np.array_equal(ti,test) and np.array_equal(y,oldy,equal_nan=True)
    labels[(seed,q,mode)]=y
    mu=ar(pred['mu']);sd=ar(pred['sd']);mask=app[ti];actual=truth[ti];known=np.isfinite(base[ti])&mask
    mu[known]=np.log1p(base[ti][known])-np.log(2);sd[known]=0
    estimate=np.maximum(np.exp(mu+np.log(2))-1,0);err=np.abs(estimate-actual);learned=mask&(stage[None,:]>0);near=learned&(actual>=1/1.1)&(actual<=1.1)
    latent=np.log1p(actual)-np.log(2);cover=(latent>=mu-1.95996398454005*sd)&(latent<=mu+1.95996398454005*sd)
    hard=np.all((mu<=0)|~mask,axis=1);feasible=np.all((actual<=1+1e-10)|~mask,axis=1);ctrl=np.argmax(np.where(mask,actual,-np.inf),axis=1)
    prob=np.array([.5*math.erfc(x) for x in (mu/np.maximum(sd,1e-12)/np.sqrt(2)).flat]).reshape(mu.shape);prob[~mask]=1;prob[known&(base[ti]<=1+1e-10)]=1;prob[known&(base[ti]>1+1e-10)]=0
    calc={'RatioMAE':err[learned].mean(),'CriticalRatioMAE':err[np.arange(len(ti)),ctrl].mean(),'NearBoundaryRatioMAE':err[near].mean(),'Coverage95':cover[learned].mean(),'Brier':np.mean((prob.prod(axis=1)-feasible)**2),
     'TP':sum(hard&feasible),'FP':sum(hard&~feasible),'FN':sum(~hard&feasible),'TN':sum(~hard&~feasible)}
    estimates[(seed,q,mode)]=calc
    m=next(r for r in metrics if int(r['Seed'])==seed and int(r['Prefix'])==q and r['Representation']==mode)
    for k,v in calc.items():eq(stem+'/'+k,v,m[k])
    ss=[r for r in screens if int(r['Seed'])==seed and int(r['Prefix'])==q and r['Representation']==mode];assert len(ss)==16
    for r in ss:
     j=int(r['ScreenIndex'])-1;use=mask[:,j];eq(stem+f'/screen{j+1}/MAE',err[use,j].mean() if use.any() else math.nan,r['RatioMAE'])
     use=learned[:,j];eq(stem+f'/screen{j+1}/coverage',cover[use,j].mean() if use.any() else math.nan,r['Coverage95'])
   assert np.array_equal(labels[(seed,q,'shared_basic37')],labels[(seed,q,'shared_plus_derived49')],equal_nan=True)
 draw=np.loadtxt(d/'seed_bootstrap_indices.csv',delimiter=',',dtype=int)-1;assert draw.shape==(2000,20) and draw.min()>=0 and draw.max()<20
 for r in tab(d/'paired_seed_intervals.csv'):
  q=int(r['Prefix']);k=r['Metric'];delta=np.array([estimates[(s,q,'shared_plus_derived49')][k]-estimates[(s,q,'shared_basic37')][k] for s in range(83001,83021)])
  means=np.nanmean(delta[draw],axis=1);ci=np.quantile(means[np.isfinite(means)],[.025,.975],method='linear')
  for name,value in [('AugmentedMinusBasic',np.nanmean(delta)),('Lower95',ci[0]),('Upper95',ci[1]),('DefinedPairs',np.isfinite(delta).sum()),('FiniteBootstrapDraws',np.isfinite(means).sum())]:eq(f'prefix{q}/{k}/{name}',value,r[name])
 o.mkdir();(o/'checks.json').write_text(json.dumps(checks,indent=2)+'\n')
 result={'Pass':True,'Checks':len(checks),'Fits':120,'ExactPairedTrainingLabels':True,'TeacherPrefixVerified':True,'FixedTestCandidates':384,'FixedTestFamilies':16,'Exploratory':True,'ReferenceFilesWritten':0,'ReferenceImplementationPreserved':True,
  'IntervalCheck':'Arithmetic independently recomputed using the actual exported MATLAB bootstrap indices; not an independent RNG or sampling-design validation.',
  'CreatedUTC':datetime.now(timezone.utc).isoformat(),'SourceSHA256':sha(Path(__file__)),'D2RunReportSHA256':sha(d/'run_report.json'),'ChecksSHA256':sha(o/'checks.json')}
 (o/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
