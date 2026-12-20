from pathlib import Path
import csv,json,math,sys,datetime,traceback
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'Code/Analysis/Audit'))
from audit_common import Audit,sha,NAN,mean,median,num,boolean,paired_interval
from matv5_numeric import load,scalar,vector,rows
from audit_benchmark import endpoint
METHODS=['UpdatedARD','DPOF'];SEEDS=list(range(83001,83021));BUDGETS=[900,1800,2700]
def execute(a,out):
    benchmark=ROOT/'Results/formal';prepared=ROOT/'Data/Analysis/Prepared'
    run=a.json(benchmark/'run_report.json');a.check(run['Pass'] and run['Trajectories']==40 and run['NewFESolves']==0,'40 accepted replay gate')
    for name in ['source_binding.json','input_and_dependency_manifest.json']:
        manifest=a.json(ROOT/'Protocol'/name)
        for f in manifest['Files']:a.equal(a.bind(ROOT/f['Path']),f['SHA256'],'Bound dependency '+f['Path'])
    cp=prepared/'catalogue/catalogue.mat';vp=prepared/'vault/sealed_vault.mat';a.bind(cp);a.bind(vp)
    C=load(cp,['C'])['C'];V=load(vp,['truth','stageCosts'])
    mass=vector(C['Mass']);app=rows(C['Applicable']);base=rows(C['BaseRatio']);stage=[int(x) for x in vector(C['ScreenStage'])]
    search=[bool(x) for x in vector(C['DiscoveryMask'])];test=[bool(x) for x in vector(C['TestMask'])];truth=rows(V['truth']);stored=rows(V['stageCosts'])
    designs=a.json(ROOT/'Data/Analysis/designs.json');a.equal(len(designs),1152,'1152 designs')
    ids=[d['id'] for d in designs];families=[d['family'] for d in designs];topology=[d['topology'] for d in designs];packages=[d['connection_package'] for d in designs]
    provenance=[{'Package':x} for x in packages]
    a.check(len(set(ids))==1152 and sum(search)==768 and sum(test)==384,'Unique ids and 768/384 partition')
    sf={families[i] for i in range(1152) if search[i]};tf={families[i] for i in range(1152) if test[i]}
    a.check(len(sf)==32 and len(tf)==16 and not sf&tf,'Disjoint whole-family split')
    for i,d in enumerate(designs):a.equal(search[i],d['partition']=='discovery','Declared input partition')
    feasible=[search[i] and all(not app[i][j] or truth[i][j]<=1+1e-10 for j in range(16)) for i in range(1152)]
    optimum=min(mass[i] for i in range(1152) if feasible[i]);a.equal(run['OracleMinimumMass_kg'],optimum,'Reporting-only oracle')
    preparation=scalar(C['Preparation_s']);prep0=scalar(C['PreparationStage0_s']);prepf=scalar(C['PreparationFeatures_s'])
    a.equal(preparation,prep0+prepf,'Common preparation');a.equal(prep0,sum(stored[i][0] for i in range(1152) if search[i]),'Common stagezero sum')
    endpoints=a.index(a.csv(benchmark/'cost_endpoints.csv'),['Method','Seed','Budget_s']);a.equal(len(endpoints),120,'120 endpoints')
    exposure=a.index(a.csv(benchmark/'label_exposure.csv'),['Method','Seed','Budget_s','Screen']);a.equal(len(exposure),1920,'1920 exposure rows')
    costs=a.index(a.csv(benchmark/'cost_components.csv'),['Method','Seed','Budget_s']);a.equal(len(costs),120,'120 cost rows')
    events=a.index(a.csv(benchmark/'first_events.csv'),['Method','Seed','Event']);a.equal(len(events),160,'160 events')
    walls=a.index(a.csv(benchmark/'trajectory_wall.csv'),['Method','Seed']);a.equal(len(walls),40,'40 wall records')
    names=['GrossNormalStress','CHS_Dt','PhysicalFullSpanSlenderness','ConditionalSLS','FrequencyGap','FrequencyFirst','ElasticBuckling10OverEta','FatigueLeg','FatigueBrace','FatigueCrossbar','FlangeBolt','FlangePlateBending','FlangePlateShear','GussetBolt','GussetCentralPlate','GussetCoverPlates']
    a.check(stage==[1,0,1,1,1,1,3,2,2,2,2,2,2,2,2,2],'Screen stages')
    results={};common={}
    for seed in SEEDS:
      for method in METHODS:
        label=f'{method}_{seed}';path=benchmark/'trajectories'/f'{label}.mat';a.bind(path);s=load(path,['state'])['state']
        qi=[int(x)-1 for x in vector(s['IDs'])];initial=[int(x)-1 for x in vector(s['InitialIDs'])];n=len(qi)
        a.check(12<=n<=120 and len(set(qi))==n and qi[:12]==initial,'Unique paid initialization '+label)
        a.check(len({families[i] for i in initial})==12 and all(search[i] and not test[i] for i in qi),'Query family membership '+label)
        for form in ['N','V','X1','X2','X3','Lambda']:a.equal(sum(topology[i]==form for i in initial),2,'Initial form balance '+label)
        if seed in common:a.check(initial==common[seed],'Paired identical initial sequence')
        else:common[seed]=initial
        a.equal(scalar(s['Seed']),seed,'Saved seed');a.check(not scalar(s['ImplementationIntegrationOnly']) and scalar(s['InitialCount'])==12,'Formal mode')
        a.equal(scalar(s['CommonPreparation_s']),preparation,'Identical common preparation')
        a.equal(scalar(s['MaximumQueryBudget']),120,'Query cap');a.check(vector(s['CostCutoffs_s'])==BUDGETS,'Fixed cost checkpoints')
        if not scalar(s['InitialAudit']['BalancedPackageFallbackUsed']):
            for package in ['B00','B10','B01','B11']:a.equal(sum(provenance[i]['Package']==package for i in initial),3,'Initial package balance when no fallback')
        frozen=[int(x)-1 for x in vector(s['FrozenPosteriorTrainingIDs'])]
        a.check(frozen==(initial if method=='FrozenARD' and n>12 else []),'Frozen posterior membership '+label)
        Y=rows(s['Y']);obs=rows(s['Observed']);paid=rows(s['StageCosts_s']);selectors=vector(s['SelectorElapsed_s']);times=vector(s['CumulativeQueryEquivalent_s'])
        best=vector(s['BestMass_kg']);cert=[bool(x) for x in vector(s['MassOptimalityCertificate'])];rawfeasible=vector(s['Feasible']);rawfailed=vector(s['ExactInfeasible'])
        lookup=vector(s['MeasuredOracleWall_s']);replay=vector(s['ReplayLookupAndSelector_s'])
        a.check(not any(vector(s['NumericalFailure'])),'No recoded numerical failures')
        a.check(all(len(x)==16 for x in Y) and len(Y)==n,'Response shape')
        rejected=[any(app[i][j] and math.isfinite(base[i][j]) and base[i][j]>1+1e-10 for j in range(16)) for i in range(1152)]
        total=preparation;inc=NAN;seen=set()
        for k,i in enumerate(qi):
            if k>=12:a.check(times[k-1]<2700 and not cert[k-1],'Legal continuation after previous completed call')
            a.check(not rejected[i],'Queried exact stage-zero eligible candidate')
            if k>=12 and math.isfinite(inc):a.check(mass[i]<inc-1e-7,'Incumbent mass pruning')
            if k>=12 and method=='Mass':
                available=[v for v in range(1152) if search[v] and v not in seen and not rejected[v] and (not math.isfinite(inc) or mass[v]<inc-1e-7)]
                a.equal(i,min(available,key=lambda v:(mass[v],ids[v])),'Mass-order choice')
            last=3
            for st in range(4):
                if any(app[i][j] and stage[j]<=st and truth[i][j]>1+1e-10 for j in range(16)):last=st;break
            a.equal(scalar(s['Records'][k]['CompletedStage']),last,'Paid terminal stage '+label)
            for j in range(16):
                expected=app[i][j] and stage[j]<=last
                if app[i][j]:a.equal(obs[k][j],expected,'Applicable observed mask')
                a.equal(Y[k][j],truth[i][j] if expected else NAN,'Observed label or NaN')
            for st in range(4):a.equal(paid[k][st],stored[i][st] if st<=last else 0,'Paid-prefix stage cost')
            fail=any(app[i][j] and stage[j]<=last and truth[i][j]>1+1e-10 for j in range(16))
            good=all(not app[i][j] or (stage[j]<=last and truth[i][j]<=1+1e-10) for j in range(16))
            a.equal(rawfailed[k],fail,'Known failure');a.equal(rawfeasible[k],good,'Verified feasibility')
            if fail:rejected[i]=True
            if good:inc=min(inc,mass[i]) if math.isfinite(inc) else mass[i]
            a.equal(best[k],inc,'Verified incumbent');seen.add(i)
            expectedcert=math.isfinite(inc) and not any(search[v] and mass[v]<inc-1e-7 and not rejected[v] for v in range(1152))
            a.equal(cert[k],expectedcert,'Certificate from observed lighter rejections')
            a.check(selectors[k]>=0,'Nonnegative measured selector elapsed');total+=sum(paid[k][1:])+selectors[k];a.equal(times[k],total,'Query-equivalent cost formula')
            a.check(lookup[k]>=0,'Nonnegative lookup elapsed');a.equal(replay[k],sum(lookup[:k+1])+sum(selectors[:k+1]),'Replay lookup/selector separately reconciled')
        stop='mass_certificate' if cert[-1] else 'query_cap' if n==120 else 'cost_budget' if times[-1]>=2700 else 'no_available_candidates'
        curve=a.csv(benchmark/'curves'/f'{label}.csv');a.equal(len(curve),n,'Curve rows')
        for k,row in enumerate(curve):
            loss=(max(0,1-optimum/best[k]) if math.isfinite(best[k]) else 1) if math.isfinite(optimum) else NAN
            a.row(row,dict(CompletedPaidCost_s=times[k],VerifiedBestMass_kg=best[k],NormalizedLoss=loss),'Curve')
        for cap in BUDGETS:
            key=(method,str(seed),str(cap));e=endpoint(times,best,cert,preparation,optimum,cap);e['StopReason']=stop;a.row(endpoints[key],e,'Endpoint '+str(key));results[key]=e;q=e['CompletedQueries']
            for j,name in enumerate(names):
                observedn=sum(math.isfinite(Y[k][j]) for k in range(q));usedn=0
                if q>12 and stage[j]>0 and method in ['UpdatedARD','DPOF']:
                    usedn=sum(math.isfinite(Y[k][j]) for k in range(12 if method=='FrozenARD' else q-1))
                ex=dict(CompletedQueries=q,Stage=stage[j],QueriedApplicableN=sum(app[qi[k]][j] for k in range(q)),ObservedApplicableN=observedn,
                    AvailableTrainingLabelN=observedn if stage[j]>0 else 0,PosteriorTrainingLabelNAtLastSelection=usedn)
                a.row(exposure[key+(name,)],ex,'Exposure')
            components=dict(CompletedQueries=q,CommonStoredStage0_s=prep0 if preparation<=cap else 0,CommonMeasuredFeatures_s=prepf if preparation<=cap else 0,
              PaidStage1_s=sum(paid[k][1] for k in range(q)),PaidStage2_s=sum(paid[k][2] for k in range(q)),PaidStage3_s=sum(paid[k][3] for k in range(q)),SelectorAndTrainingElapsed_s=sum(selectors[:q]))
            components['CompletedCostTotal_s']=sum(v for k,v in components.items() if k!='CompletedQueries');a.row(costs[key],components,'Cost components')
            a.equal(components['CompletedCostTotal_s'],e['LastCompletedPaidCost_s'],'Endpoint cost reconciliation')
        flags=[[math.isfinite(m) for m in best], [math.isfinite(optimum) and math.isfinite(m) and m<=1.01*optimum for m in best],
          [math.isfinite(optimum) and math.isfinite(m) and m<=optimum+1e-7 for m in best],cert]
        for event,flag in zip(['first_feasible','first_within_1pct','first_optimum','first_certification'],flags):
            q=next((k for k,x in enumerate(flag) if x and times[k]<=2700),None);allq=next((k for k,x in enumerate(flag) if x),None)
            ev=dict(EventReferenceDefined=math.isfinite(optimum) if event in ['first_within_1pct','first_optimum'] else True,Found=q is not None,
              FirstCompletedPaidCost_s=times[q] if q is not None else NAN,QueryIndex=q+1 if q is not None else NAN,
              FoundInExecutedTrajectory=allq is not None,FirstExecutedPaidCost_s=times[allq] if allq is not None else NAN,
              FirstExecutedQueryIndex=allq+1 if allq is not None else NAN,TerminalSpent_s=times[-1],
              LastBudgetAdmissibleSpent_s=results[(method,str(seed),'2700')]['LastCompletedPaidCost_s'],CostCap_s=2700,QueryCap=120,ExecutedQueries=n,StopReason=stop)
            a.row(events[(method,str(seed),event)],ev,'First event')
        position=(METHODS.index(method)-(seed-83001))%2+1;a.equal(walls[(method,str(seed))]['ExecutionPosition'],position,'Rotated execution position')
        a.check(num(walls[(method,str(seed))]['TrajectoryWallIncludingOutputWrites_s'])>=0,'Actual wall recorded separately')
                                                                             
    for seed in SEEDS:
        path=ROOT/'Data/Reference'/f'UpdatedARD_{seed}.mat';a.bind(path);old=load(path,['state'])['state']
        new=load(benchmark/'trajectories'/f'UpdatedARD_{seed}.mat',['state'])['state']
        for field in ['IDs','Y','Observed','Feasible','ExactInfeasible','BestMass_kg','MassOptimalityCertificate','StageCosts_s','InitialIDs']:
            x,y=old[field].data,new[field].data;a.equal(len(x),len(y),'Reference dimensions')
            for xx,yy in zip(x,y):a.equal(xx,yy,'Reference exact numeric '+field,atol=0,rtol=0)
    dp=benchmark/'bootstrap_indices.csv';a.bind(dp)
    with dp.open() as f:raw=[[int(v)-1 for v in row] for row in csv.reader(f)]
    a.check(len(raw)==20 and all(len(row)==2000 for row in raw),'20x2000 paired draw indices')
    a.check(all(0<=v<20 for row in raw for v in row),'Index bounds')
    draws=[[raw[i][j] for i in range(20)] for j in range(2000)]
    contrasts=a.csv(benchmark/'paired_contrasts.csv');a.equal(len(contrasts),6,'Six fixed loss/area contrasts')
    for row in contrasts:
        delta=[results[('UpdatedARD',str(s),row['Budget_s'])][row['Metric']]-results[('DPOF',str(s),row['Budget_s'])][row['Metric']] for s in SEEDS]
        point,lo,hi=paired_interval(delta,draws)
        a.row(row,dict(PairedSeeds=20,MeanDifference=point,Lower95=lo,Upper95=hi,UpdatedLower=sum(x<0 for x in delta),Ties=sum(x==0 for x in delta),UpdatedHigher=sum(x>0 for x in delta)),'Paired interval independent arithmetic')
    summary=[]
    for method in METHODS:
        for cap in BUDGETS:
            group=[results[(method,str(s),str(cap))] for s in SEEDS];masses=[e['VerifiedMass_kg'] for e in group if e['HasVerifiedFeasible']]
            summary.append(dict(Method=method,Budget_s=cap,Seeds=20,FeasibleReturns=len(masses),MeanLoss=mean(e['NormalizedLoss'] for e in group),MeanNormalizedAUC=mean(e['NormalizedLossAUC'] for e in group),MeanConditionalMass_kg=mean(masses),WithinOnePercentReturns=sum(e['WithinOnePercentOptimalMass'] for e in group),OptimumReturns=sum(e['HasVerifiedFeasible'] and e['VerifiedMass_kg']<=optimum+1e-7 for e in group),Certificates=sum(e['MassCertificate'] for e in group),MeanCompletedQueries=mean(e['CompletedQueries'] for e in group),MeanCompletedPaidCost_s=mean(e['LastCompletedPaidCost_s'] for e in group)))
    with (out/'endpoint_summary.csv').open('x',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(summary[0]));w.writeheader();w.writerows(summary)
                                                                                     
    plot=[]
    for method in METHODS:
        states=[]
        for seed in SEEDS:
            s=load(benchmark/'trajectories'/f'{method}_{seed}.mat',['state'])['state'];states.append((vector(s['CumulativeQueryEquivalent_s']),vector(s['BestMass_kg']),vector(s['MassOptimalityCertificate'])))
        for cap in range(0,2701,30):
            values=[endpoint(t,b,c,preparation,optimum,cap if cap else 1e-12) for t,b,c in states]
            plot.append(dict(Method=method,Cost_s=cap,MeanLoss=mean(x['NormalizedLoss'] for x in values),FeasibleRate=mean(x['HasVerifiedFeasible'] for x in values),SeedN=20))
    with (out/'mean_curve.csv').open('x',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(plot[0]));w.writeheader();w.writerows(plot)
    return {'Trajectories':40,'EndpointRows':120,'ExposureRows':1920,'CostRows':120,'EventRows':160,'PairedIntervals':6,'ReferenceTrajectoriesExactlyMatched':20,'Summary':summary,'RunReportSHA256':sha(benchmark/'run_report.json'),'IntervalScope':'Arithmetic over the actual exported fixed-seed paired bootstrap indices, not independent coverage validation'}
def main():
    out=ROOT/'Verification/independent_audit';out.mkdir(parents=True,exist_ok=False);a=Audit();report={'Pass':False,'NewFESolves':0,'NewModelFits':0,'IndependentArithmetic':True}
    try:report.update(execute(a,out));report['Pass']=True
    except Exception as e:report['Error']={'Type':type(e).__name__,'Message':str(e),'Traceback':traceback.format_exc()}
    report.update(Checks=a.checks,InputFiles=list(a.files.values()),SourceSHA256=sha(Path(__file__)),CreatedUTC=datetime.datetime.now(datetime.timezone.utc).isoformat())
    (out/'report.json').write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
    print(json.dumps({k:report[k] for k in ['Pass','Checks']})+ (' '+str(report['Error']) if 'Error' in report else ''));return 0 if report['Pass'] else 1
if __name__=='__main__':sys.exit(main())
