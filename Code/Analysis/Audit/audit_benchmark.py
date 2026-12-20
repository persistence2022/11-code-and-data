                                                                                 
from pathlib import Path
import math
from audit_common import NAN,mean,median,num,boolean,paired_interval
from matv5_numeric import load,scalar,vector,rows

METHODS=['Mass','Random','FrozenARD','UpdatedARD','UpdatedGeometry'];SEEDS=list(range(83001,83021));BUDGETS=[900,1800,2700]

def endpoint(times,best,cert,preparation,optimum,cap):
    eligible=[i for i,t in enumerate(times) if t<=cap];q=eligible[-1]+1 if eligible else 0
    defined=math.isfinite(optimum) and optimum>0;mass=best[q-1] if q else NAN;have=math.isfinite(mass)
    loss=(max(0,1-optimum/mass) if have else 1) if defined else NAN
    area=0;cursor=0;held=1
    for i in eligible:
        area+=(times[i]-cursor)*held;cursor=times[i];held=max(0,1-optimum/best[i]) if math.isfinite(best[i]) else 1
    auc=(area+(cap-cursor)*held)/cap if defined else NAN
    crossing=next((t for t in times if t>cap),None)
    return dict(OracleReferenceDefined=defined,HasVerifiedFeasible=have,WithinOnePercentOptimalMass=defined and have and mass<=1.01*optimum,
      VerifiedMass_kg=mass,NormalizedLoss=loss,NormalizedLossAUC=auc,CompletedQueries=q,
      LastCompletedPaidCost_s=times[q-1] if q else preparation if preparation<=cap else 0,
      MassCertificate=cert[q-1] if q else False,FirstCrossingOvershoot_s=crossing-cap if crossing is not None else 0)

def audit_benchmark(a,prepared,benchmark,draws):
    prepared=Path(prepared);benchmark=Path(benchmark);runpath=benchmark/'run_report.json';run=a.json(runpath)
    a.check(run['Pass'] and run['Trajectories']==100 and run['SeedN']==20,'Complete formal benchmark gate')
    prep=a.json(prepared/'preparation_report.json');a.check(prep['Pass'],'Preparation accepted')
    cp=prepared/'catalogue/catalogue.mat';vp=prepared/'vault/sealed_vault.mat'
    a.equal(a.bind(cp),prep['CatalogueSHA256'],'Catalogue hash');a.equal(a.bind(vp),prep['VaultSHA256'],'Vault hash')
    C=load(cp,['C'])['C'];V=load(vp,['truth','stageCosts']);mass=vector(C['Mass']);app=rows(C['Applicable']);base=rows(C['BaseRatio']);stage=[int(x) for x in vector(C['ScreenStage'])]
    search=[bool(x) for x in vector(C['DiscoveryMask'])];test=[bool(x) for x in vector(C['TestMask'])];truth=rows(V['truth']);stored=rows(V['stageCosts'])
    provenance=a.csv(prepared/'catalogue/input_provenance.csv');a.check(len(mass)==len(provenance)==1152,'1152 complete inputs')
    ids=[x['ID'] for x in provenance];families=[x['Family'] for x in provenance];topology=[x['Topology'] for x in provenance];packages=[x['Package'] for x in provenance]
    a.equal(len(set(ids)),1152,'Unique catalogue IDs')
    vp_rows=a.csv(prepared/'vault/vault_provenance.csv');a.equal(len(vp_rows),1152,'Complete cost provenance')
    features=a.csv(prepared/'catalogue/input_features.csv');registry=a.csv(prepared/'catalogue/feature_registry.csv')
    a.equal(len(features),1152,'Complete input features');a.equal(len(registry),49,'Feature registry columns')
    aug=rows(C['FAugmented']);basic=rows(C['FGeometry']);basiccols=[j for j,r in enumerate(registry) if boolean(r['InGeometry'])]
    a.equal(len(basiccols),37,'Common basic feature block')
    for i in range(1152):
        a.row(provenance[i],dict(Mass_kg=mass[i],Search=search[i],FixedTest=test[i]),'Numeric catalogue provenance')
        a.equal(vp_rows[i]['ID'],ids[i],'Vault/candidate order')
        a.equal(vp_rows[i]['Package'],packages[i],'Vault/candidate connection package')
        for st in range(4):
            a.check(math.isfinite(stored[i][st]) and stored[i][st]>0,'Positive complete stored stage cost')
            a.equal(vp_rows[i][f'StoredStage{st}_s'],stored[i][st],'Independent stored-cost CSV/MAT')
        a.equal(provenance[i]['StoredStage0_s'],stored[i][0],'Common stage-zero provenance')
        for j in range(16):
            a.check((math.isfinite(truth[i][j]) and truth[i][j]>=0) if app[i][j] else math.isnan(truth[i][j]),'Applicable truth/absence domain')
            a.check((math.isfinite(base[i][j]) and base[i][j]==truth[i][j]) if app[i][j] and stage[j]==0 else math.isnan(base[i][j]),'No future response in base block')
        for j,col in enumerate(registry):a.equal(features[i][col['Name']],aug[i][j],'Feature numeric provenance')
        for j,k in enumerate(basiccols):a.equal(basic[i][j],aug[i][k],'Same basic block in both models')
    a.check(sum(search)==768 and sum(test)==384 and all(x!=y for x,y in zip(search,test)),'Search/test candidate split')
    sf={families[i] for i in range(1152) if search[i]};tf={families[i] for i in range(1152) if test[i]}
    a.check(len(sf)==32 and len(tf)==16 and not sf&tf,'Whole-family split')
    feasible=[search[i] and all(not app[i][j] or truth[i][j]<=1+1e-10 for j in range(16)) for i in range(1152)]
    optimum=min((mass[i] for i in range(1152) if feasible[i]),default=NAN)
    a.equal(run['OracleMinimumMass_kg'],optimum,'Independent catalogue optimum');a.equal(run['SearchFeasibleCandidates'],sum(feasible),'Catalogue feasible count')
    preparation=scalar(C['Preparation_s']);prep0=scalar(C['PreparationStage0_s']);prepf=scalar(C['PreparationFeatures_s'])
    a.equal(preparation,prep0+prepf,'Preparation sum')
    a.equal(prep0,sum(stored[i][0] for i in range(1152) if search[i]),'All search stage-zero costs prepaid')
    a.equal(prepf,sum(num(provenance[i]['MeasuredFeaturePreparation_s']) for i in range(1152) if search[i]),'All search feature preparation prepaid')
    endpoints=a.index(a.csv(benchmark/'cost_endpoints.csv'),['Method','Seed','Budget_s']);a.check(len(endpoints)==300,'300 endpoints')
    exposure=a.index(a.csv(benchmark/'label_exposure.csv'),['Method','Seed','Budget_s','Screen']);a.check(len(exposure)==4800,'4800 label-exposure rows')
    costs=a.index(a.csv(benchmark/'cost_components.csv'),['Method','Seed','Budget_s']);a.check(len(costs)==300,'300 cost rows')
    events=a.index(a.csv(benchmark/'first_events.csv'),['Method','Seed','Event']);a.check(len(events)==400,'400 event rows')
    walls=a.index(a.csv(benchmark/'trajectory_wall.csv'),['Method','Seed']);a.check(len(walls)==100,'100 trajectory wall rows')
    names=['GrossNormalStress','CHS_Dt','PhysicalFullSpanSlenderness','ConditionalSLS','FrequencyGap','FrequencyFirst','ElasticBuckling10OverEta',
      'FatigueLeg','FatigueBrace','FatigueCrossbar','FlangeBolt','FlangePlateBending','FlangePlateShear','GussetBolt','GussetCentralPlate','GussetCoverPlates']
    a.check(stage==[1,0,1,1,1,1,3,2,2,2,2,2,2,2,2,2],'Declared screen-stage vector')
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
                if q>12 and stage[j]>0 and method in ['FrozenARD','UpdatedARD','UpdatedGeometry']:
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
        position=(METHODS.index(method)-(seed-83001))%5+1;a.equal(walls[(method,str(seed))]['ExecutionPosition'],position,'Rotated execution position')
        a.check(num(walls[(method,str(seed))]['TrajectoryWallIncludingOutputWrites_s'])>=0,'Actual wall recorded separately')
    summary=a.csv(benchmark/'endpoint_summary.csv');a.equal(len(summary),15,'Summary rows')
    a.check(set(a.index(summary,['Method','Budget_s']))=={(m,str(b)) for m in METHODS for b in BUDGETS},'Complete unique summary keys')
    for row in summary:
        group=[results[(row['Method'],str(seed),row['Budget_s'])] for seed in SEEDS];masses=[e['VerifiedMass_kg'] for e in group if e['HasVerifiedFeasible']]
        a.row(row,dict(Seeds=20,FeasibleReturns=len(masses),FeasibleReturnRate=len(masses)/20,
          WithinOnePercentReturns=sum(e['WithinOnePercentOptimalMass'] for e in group),WithinOnePercentRate=mean(e['WithinOnePercentOptimalMass'] for e in group),
          MeanConditionalMass_kg=mean(masses),MedianConditionalMass_kg=median(masses),MeanLoss=mean(e['NormalizedLoss'] for e in group),
          MeanNormalizedAUC=mean(e['NormalizedLossAUC'] for e in group),MeanLastCompletedPaidCost_s=mean(e['LastCompletedPaidCost_s'] for e in group),
          MeanCompletedQueries=mean(e['CompletedQueries'] for e in group),Certificates=sum(e['MassCertificate'] for e in group)),'Seed summary')
    joint=a.csv(benchmark/'paired_feasibility_counts.csv');a.equal(len(joint),12,'Paired feasibility rows')
    a.check(set(a.index(joint,['Method','Comparator','Budget_s']))=={('UpdatedARD',m,str(b)) for m in METHODS if m!='UpdatedARD' for b in BUDGETS},'Complete unique feasibility contrasts')
    for row in joint:
        pairs=[(results[('UpdatedARD',str(seed),row['Budget_s'])],results[(row['Comparator'],str(seed),row['Budget_s'])]) for seed in SEEDS]
        both=[x['VerifiedMass_kg']-y['VerifiedMass_kg'] for x,y in pairs if x['HasVerifiedFeasible'] and y['HasVerifiedFeasible']]
        a.row(row,dict(PairedSeeds=20,NeitherFeasible=sum(not x['HasVerifiedFeasible'] and not y['HasVerifiedFeasible'] for x,y in pairs),
          OnlyMethodFeasible=sum(x['HasVerifiedFeasible'] and not y['HasVerifiedFeasible'] for x,y in pairs),OnlyComparatorFeasible=sum(not x['HasVerifiedFeasible'] and y['HasVerifiedFeasible'] for x,y in pairs),
          BothFeasible=len(both),MeanMassDifferenceBothFeasible_kg=mean(both)),'Joint feasible denominator')
    contrasts=a.csv(benchmark/'paired_contrasts.csv');a.equal(len(contrasts),8,'Paired contrast count')
    a.check(set(a.index(contrasts,['Method','Comparator','Budget_s','Metric']))=={('UpdatedARD',m,str(b),metric) for m in METHODS if m!='UpdatedARD' for b,metric in [(1800,'NormalizedLoss'),(2700,'NormalizedLossAUC')]},'Complete paired interval keys')
    for row in contrasts:
        delta=[results[('UpdatedARD',str(seed),row['Budget_s'])][row['Metric']]-results[(row['Comparator'],str(seed),row['Budget_s'])][row['Metric']] for seed in SEEDS]
        point,lo,hi=paired_interval(delta,draws[20]);a.row(row,dict(PairedSeeds=20,AllDefined=all(math.isfinite(x) for x in delta),MeanDifference=point,Lower95=lo,Upper95=hi),'Paired seed interval')
    return (dict(BenchmarkRunReportSHA256=a.bind(runpath),Trajectories=100,CurveRows=sum(len(a.csv(benchmark/'curves'/f'{m}_{s}.csv')) for m in METHODS for s in SEEDS),
      EndpointRows=300,ExposureRows=4800,CostRows=300,EventRows=400,PairedIntervals=8,StoredCostEstimand='Common stage0+feature, paid stage1-3 payload costs, measured selector/training elapsed; not full execution wall'),
      dict(C=C,truth=truth,stored=stored,ids=ids,families=families,topology=topology,packages=packages,app=app,base=base,stage=stage,search=search,test=test))
