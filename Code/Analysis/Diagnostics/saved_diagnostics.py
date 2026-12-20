                                                                                 

                                                                                      
                                                                                  
   
from pathlib import Path
import sys,csv,json,hashlib,math,time,argparse
from datetime import datetime,timezone
sys.dont_write_bytecode=True
R=Path(__file__).resolve().parents[3];A=R/'Code/Analysis';DATA=R/'Data/Analysis';RESULTS=R/'Results/Analysis';VER=R/'Verification/Analysis'
sys.path.insert(0,str(A/'Audit'));sys.path.insert(0,str(A))
from verify_analysis import verify
verify(R)

import numpy as np
from matv5_numeric import load,vector,rows,scalar

METHODS=['Mass','Random','FrozenARD','UpdatedARD','UpdatedGeometry'];SEEDS=range(83001,83021);BUDGETS=[900,1800,2700]
bindings={}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def bind(p):
 p=Path(p);bindings[str(p)]=sha(p);return p
def js(p):return json.loads(bind(p).read_text(encoding='utf-8-sig'))
def tab(p):return list(csv.DictReader(bind(p).open(encoding='utf-8-sig',newline='')))
def mat(p,var):return load(bind(p),[var])[var]
def arr(x):return np.array(rows(x),float)
def vec(x):return np.array(vector(x),float)
def csvout(out,name,data):
 assert data;path=out/name;assert not path.exists()
 with path.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def endpoint(times,best,opt,cap):
 loss=np.where(np.isfinite(best),np.maximum(0,1-opt/best),1.)
 valid=np.where(times<=cap)[0];q=int(valid[-1]+1) if len(valid) else 0
 value=float(loss[q-1]) if q else 1.;bm=float(best[q-1]) if q else math.nan
 wait=quality=0.;cursor=0.;held=1.;have=False
 for t,m,l in zip(times,best,loss):
  if t>cap:break
  if have:quality+=(t-cursor)*held
  else:wait+=t-cursor
  cursor=t;held=l;have=bool(np.isfinite(m))
 if have:quality+=(cap-cursor)*held
 else:wait+=cap-cursor
 return dict(CompletedQueries=q,HasFeasible=bool(np.isfinite(bm)),BestMass_kg=bm,Loss=value,
  WaitAreaNormalized=wait/cap,QualityAreaNormalized=quality/cap,AUC=(wait+quality)/cap)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--output',required=True);p=ap.parse_args();out=(R/p.output).resolve()
 assert out.is_relative_to(R) and not out.exists();timer=time.perf_counter()
 protocol=js(DATA/'diagnostic_protocol.json');assert protocol['Exploratory']
 gate=js(VER/'CombinedAudit/report.json');assert gate['Pass'] and gate['Mode']=='all'
 prep=DATA/'Prepared';pr=js(prep/'preparation_report.json');assert pr['Pass']
 assert sha(prep/'catalogue/catalogue.mat')==pr['CatalogueSHA256'] and sha(prep/'vault/sealed_vault.mat')==pr['VaultSHA256']
 C=mat(prep/'catalogue/catalogue.mat','C');vault=load(bind(prep/'vault/sealed_vault.mat'),['truth','stageCosts'])
 truth=arr(vault['truth']);costs=arr(vault['stageCosts']);app=arr(C['Applicable']).astype(bool);base=arr(C['BaseRatio']);stage=vec(C['ScreenStage']).astype(int)
 prov=tab(prep/'catalogue/input_provenance.csv');assert len(prov)==1152
 ids=[x['ID'] for x in prov];families=np.array([x['Family'] for x in prov]);topo=np.array([x['Topology'] for x in prov]);packages=np.array([x['Package'] for x in prov])
 mass=vec(C['Mass']);search=vec(C['DiscoveryMask']).astype(bool);test=vec(C['TestMask']).astype(bool)
 registry=js(DATA/'Prepared/catalogue/feature_registry.json')
 screen_contract=tab(DATA/'screen_contract.csv')
 screens=[r['Name'] for r in screen_contract]
 assert len(screens)==16 and len(set(screens))==16
 assert np.array_equal(stage,[int(r['SourceStage']) for r in screen_contract])
 assert np.allclose(truth[0],[float(r['ExactRatio']) for r in screen_contract],rtol=0,atol=1e-12)
 feasible=np.all((truth<=1+1e-10)|~app,axis=1);opt=float(mass[search&feasible].min())
 med=costs.copy()
 for f in sorted(set(families)):
  for t in sorted(set(topo)):
   use=np.where((families==f)&(topo==t))[0];assert len(use)==4 and len(set(packages[use]))==4
   med[use]=np.median(costs[use],axis=0)
 originalPrep=scalar(C['Preparation_s']);features=scalar(C['PreparationFeatures_s']);repricePrep=float(med[search,0].sum()+features)
 bm=RESULTS/'Search';accepted=tab(bm/'cost_endpoints.csv')
 accepted={(x['Method'],int(x['Seed']),int(x['Budget_s'])):x for x in accepted}
 states={};endpointrows=[];eventrows=[];overlap=[];influence=[];contrasts=[];summary=[]
 for method in METHODS:
  for seed in SEEDS:
   st=mat(bm/f'trajectories/{method}_{seed}.mat','state');ix=vec(st['IDs']).astype(int)-1;best=vec(st['BestMass_kg']);sel=vec(st['SelectorElapsed_s']);paid=arr(st['StageCosts_s'])
   assert len(ix)==120 and not test[ix].any();original=vec(st['CumulativeQueryEquivalent_s'])
   assert np.allclose(original,originalPrep+np.cumsum(paid[:,1:].sum(axis=1)+sel),rtol=0,atol=1e-8)
   replacement=np.where(paid[:,1:]>0,med[ix,1:],0);repriced=repricePrep+np.cumsum(replacement.sum(axis=1)+sel)
   states[(method,seed)]=(ix,best,st)
   for price,times in [('original',original),('package_median',repriced)]:
    for cap in BUDGETS:
     e=endpoint(times,best,opt,cap)
     if price=='original':
      saved=accepted[(method,seed,cap)]
      assert abs(e['Loss']-float(saved['NormalizedLoss']))<1e-12 and abs(e['AUC']-float(saved['NormalizedLossAUC']))<1e-12
     endpointrows.append(dict(Pricing=price,Method=method,Seed=seed,Budget_s=cap,**e))
    flags=[np.isfinite(best),np.isfinite(best)&(best<=1.01*opt),np.isfinite(best)&(best<=opt+1e-7),vec(st['MassOptimalityCertificate']).astype(bool)]
    for name,flag in zip(['first_feasible','first_within_1pct','first_optimum','first_certification'],flags):
     hit=np.where(flag&(times<=2700))[0];q=int(hit[0]) if len(hit) else None
     eventrows.append(dict(Pricing=price,Method=method,Seed=seed,Event=name,Found=q is not None,
      EventCost_s=float(times[q]) if q is not None else math.nan,EventQuery=q+1 if q is not None else math.nan,TerminalSpent_s=float(times[-1]),Queries=len(ix)))
 look={(e['Pricing'],e['Method'],e['Seed'],e['Budget_s']):e for e in endpointrows}
 for price in ['original','package_median']:
  for cap in BUDGETS:
   for method in METHODS:
    es=[look[(price,method,s,cap)] for s in SEEDS]
    summary.append(dict(Pricing=price,Method=method,Budget_s=cap,Seeds=20,FeasibleReturns=sum(e['HasFeasible'] for e in es),
      MeanLoss=np.mean([e['Loss'] for e in es]),MeanAUC=np.mean([e['AUC'] for e in es]),
      MeanWaitArea=np.mean([e['WaitAreaNormalized'] for e in es]),MeanQualityArea=np.mean([e['QualityAreaNormalized'] for e in es])))
   for comparator in ['FrozenARD','Random','Mass','UpdatedGeometry']:
    for metric in ['Loss','AUC','WaitAreaNormalized','QualityAreaNormalized']:
     delta=np.array([look[(price,'UpdatedARD',s,cap)][metric]-look[(price,comparator,s,cap)][metric] for s in SEEDS])
     point=float(delta.mean());lo=float(min(np.delete(delta,k).mean() for k in range(20)));hi=float(max(np.delete(delta,k).mean() for k in range(20)))
     contrasts.append(dict(Pricing=price,Method='UpdatedARD',Comparator=comparator,Budget_s=cap,Metric=metric,Seeds=20,
      MeanDifference=point,LowerLossWins=int(sum(delta<-1e-12)),Ties=int(sum(abs(delta)<=1e-12)),HigherLoss=int(sum(delta>1e-12)),
      LeaveOneSeedMinimum=lo,LeaveOneSeedMaximum=hi,IntervalMeaning='Leave-one-seed point-estimate range, not confidence interval'))
     for k,s in enumerate(SEEDS):influence.append(dict(Pricing=price,Comparator=comparator,Budget_s=cap,Metric=metric,Seed=s,PairedDifference=delta[k],LeaveThisSeedOutMean=np.delete(delta,k).mean()))
 for seed in SEEDS:
  for q in [12,48,120]:
   a=states[('UpdatedARD',seed)][0][:q];b=states[('UpdatedGeometry',seed)][0][:q];common=len(set(a)&set(b))
   overlap.append(dict(Seed=seed,Prefix=q,SamePositionN=int(sum(a==b)),CommonCandidateN=common,UnionN=2*q-common,Jaccard=common/(2*q-common),Teacher='UpdatedARD',Comparator='UpdatedGeometry'))
                                                                         
 tr=RESULTS/'Transfer';cellrows=[];candidate=[];familyrows=[];trainrows=[];lengthrows=[]
 for budget in [4,6,8]:
  for mode in ['target_only','source_and_target']:
   pred=mat(tr/f'{mode}_adapt{budget:02d}.mat','prediction');ti=vec(pred['TestIDs']).astype(int)-1;train=vec(pred['TrainingIDs']).astype(int)-1
   assert len(ti)==128 and len(set(families[ti]))==16 and test[ti].all() and not test[train].any()
   mu=arr(pred['mu']);sd=arr(pred['sd']);actual=truth[ti];mask=app[ti];learned=mask&(stage[None,:]>0)
   est=np.maximum(np.exp(mu+np.log(2))-1,0);known=np.isfinite(base[ti])&mask;est[known]=base[ti][known]
   mu[known]=np.log1p(base[ti][known])-np.log(2);sd[known]=0
   actual_latent=np.log1p(actual)-np.log(2)
   cover=(actual_latent>=mu-1.95996398454005*sd)&(actual_latent<=mu+1.95996398454005*sd)
   hard=np.all((mu<=0)|~mask,axis=1);ctrl=np.argmax(np.where(mask,actual,-np.inf),axis=1)
   err=np.abs(est-actual);bias=est-actual
   names=[x['Name'] for x in registry['Columns']]
   for name,length in zip(names,vec(pred['RelativeLengths'])):lengthrows.append(dict(Mode=mode,AdaptationFamilies=budget,Feature=name,RelativeLength=length))
   for j,screen in enumerate(screens):
    vals=truth[train,j][app[train,j]];values=np.log1p(vals)-np.log(2);std=float(np.std(values,ddof=1)) if len(values)>1 else math.nan
    trainrows.append(dict(Mode=mode,AdaptationFamilies=budget,Screen=screen,Stage=int(stage[j]),N=len(vals),MinRatio=float(np.min(vals)) if len(vals) else math.nan,
      MaxRatio=float(np.max(vals)) if len(vals) else math.nan,TransformedSD=std,OutputScaleFloorActive=bool(len(vals)>1 and std<.1),ActualGPTrainingN=0 if stage[j]==0 else len(vals),
      TuningLoss=scalar(pred['Tuning']['Loss']),TuningTrials=scalar(pred['Tuning']['Trials'])))
   for k,i in enumerate(ti):
    cr=dict(Mode=mode,AdaptationFamilies=budget,ID=ids[i],Family=families[i],Topology=topo[i],Package=packages[i],
      TrueFeasible=bool(feasible[i]),PredictedFeasible=bool(hard[k]),LearnedCells=int(sum(learned[k])),
      RatioMAE=float(np.mean(err[k,learned[k]])),CriticalScreen=screens[ctrl[k]],CriticalRatioMAE=float(err[k,ctrl[k]]),Coverage95=float(np.mean(cover[k,learned[k]])))
    candidate.append(cr)
    for j in np.where(learned[k])[0]:cellrows.append(dict(Mode=mode,AdaptationFamilies=budget,ID=ids[i],Family=families[i],Topology=topo[i],Package=packages[i],Screen=screens[j],
      ActualRatio=actual[k,j],PredictedRatio=est[k,j],AbsoluteError=err[k,j],SignedError=bias[k,j],LatentMean=mu[k,j],LatentSD=sd[k,j],Coverage95=bool(cover[k,j]),TrueCritical=bool(ctrl[k]==j)))
   for f in sorted(set(families[ti])):
    use=np.where(families[ti]==f)[0];lm=learned[use]
    familyrows.append(dict(Mode=mode,AdaptationFamilies=budget,Family=f,Candidates=len(use),LearnedCells=int(lm.sum()),
      RatioMAE=float(np.mean(err[use][lm])),CriticalRatioMAE=float(np.mean(err[use,ctrl[use]])),Coverage95=float(np.mean(cover[use][lm]))))
 screenrows=[]
 for budget in [4,6,8]:
  for mode in ['target_only','source_and_target']:
   for form in ['ALL','X1','Lambda']:
    for screen in [screens[j] for j in range(16) if stage[j]>0]:
     z=[r for r in cellrows if r['Mode']==mode and r['AdaptationFamilies']==budget and r['Screen']==screen and (form=='ALL' or r['Topology']==form)]
     if not z:continue
     screenrows.append(dict(Mode=mode,AdaptationFamilies=budget,Topology=form,Screen=screen,N=len(z),RatioMAE=np.mean([r['AbsoluteError'] for r in z]),SignedBias=np.mean([r['SignedError'] for r in z]),
       Coverage95=np.mean([r['Coverage95'] for r in z]),TrueCriticalN=sum(r['TrueCritical'] for r in z)))
 transitions=[];familydelta=[];clook={(r['Mode'],r['AdaptationFamilies'],r['ID']):r for r in candidate}
 for b in [4,6,8]:
  testids=[r['ID'] for r in candidate if r['Mode']=='target_only' and r['AdaptationFamilies']==b]
  for i in testids:
   x=clook[('target_only',b,i)];y=clook[('source_and_target',b,i)];assert x['TrueFeasible']==y['TrueFeasible']
   transitions.append(dict(AdaptationFamilies=b,ID=i,Family=x['Family'],Topology=x['Topology'],Package=x['Package'],Truth=x['TrueFeasible'],
    TargetOnlyPredictedFeasible=x['PredictedFeasible'],PooledPredictedFeasible=y['PredictedFeasible'],
    TargetOnlyCorrect=x['PredictedFeasible']==x['TrueFeasible'],PooledCorrect=y['PredictedFeasible']==y['TrueFeasible'],
    OverallErrorReduction=x['RatioMAE']-y['RatioMAE'],CriticalErrorReduction=x['CriticalRatioMAE']-y['CriticalRatioMAE']))
  for f in sorted(set(families[test])):
   x=next(r for r in familyrows if r['Mode']=='target_only' and r['AdaptationFamilies']==b and r['Family']==f)
   y=next(r for r in familyrows if r['Mode']=='source_and_target' and r['AdaptationFamilies']==b and r['Family']==f)
   familydelta.append(dict(AdaptationFamilies=b,Family=f,OverallErrorReduction=x['RatioMAE']-y['RatioMAE'],CriticalErrorReduction=x['CriticalRatioMAE']-y['CriticalRatioMAE'],CoverageGain=y['Coverage95']-x['Coverage95']))
                                                                                                   
 costsummary=[]
 for scope,mask in [('all48',np.ones(len(ids),bool)),('search32',search),('test16',test)]:
  for j in range(4):
   v=costs[mask,j];costsummary.append(dict(Scope=scope,Stage=j,N=len(v),Mean_s=np.mean(v),Median_s=np.median(v),P90_s=np.quantile(v,.9),Sum_s=np.sum(v),Meaning='Stored new-formal stage payload elapsed, not current end-to-end wall'))
 oldprofile=tab(DATA/'development_profile.csv')[:20]
 out.mkdir(parents=True)
 tables={'h2_endpoint_decomposition.csv':endpointrows,'h2_summary.csv':summary,'h2_events.csv':eventrows,'h2_paired_effects_and_influence_range.csv':contrasts,
  'h2_leave_one_seed.csv':influence,'h2r_policy_prefix_overlap.csv':overlap,'h3_saved_prediction_cells.csv':cellrows,
  'h3_candidate_metrics.csv':candidate,'h3_screen_form_metrics.csv':screenrows,'h3_family_metrics.csv':familyrows,'h3_family_paired_effects.csv':familydelta,
  'h3_classification_transitions.csv':transitions,'h3_training_scale_and_tuning.csv':trainrows,'h3_relative_lengths.csv':lengthrows,
  'formal_stage_cost_distribution.csv':costsummary,'development_profile_top20.csv':oldprofile}
 for name,data in tables.items():csvout(out,name,data)
 report=dict(Pass=True,Exploratory=True,NewFESolves=0,NewModelFits=0,ReferenceFilesWritten=0,ReferenceImplementationPreserved=True,
  CreatedUTC=datetime.now(timezone.utc).isoformat(),DiagnosticElapsed_s=time.perf_counter()-timer,
  H2Trajectories=100,H2PricingDefinitions=2,H3SavedFits=6,H3TestFamilies=16,H3TestCandidates=128,
  ProtocolSHA256=sha(DATA/'diagnostic_protocol.json'),SourceSHA256=sha(Path(__file__)),
  Scope='Post-hoc accounting and prediction diagnostics on already inspected reference results; no change to accepted primary results or independent-validation claim.',
  CostSensitivity='Fixed original executed prefixes only, common within-family/topology package-median stage costs; no policy reselection or new FE timings.',
  Outputs=[dict(Path=str(out/name),SHA256=sha(out/name),Rows=len(data)) for name,data in tables.items()],
  Inputs=[dict(Path=p,SHA256=h) for p,h in bindings.items()])
 (out/'run_report.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
 print(json.dumps({k:v for k,v in report.items() if k not in ['Inputs','Outputs']},ensure_ascii=False,indent=2))
if __name__=='__main__':main()
