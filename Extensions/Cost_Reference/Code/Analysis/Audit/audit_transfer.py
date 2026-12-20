                                                                                
from pathlib import Path
import math,sys
from audit_common import NAN,mean,div,paired_interval
from matv5_numeric import load,scalar,vector,rows

def metrics(mu,sd,truth,app,stage,base):
    n=len(truth);width=len(stage);errors=[];covers=[];scores=[];targets=[];hard=[];critical=[];nearcritical=[]
    allerrors=[];logs=[];nearerrors=[];knownn=positive=zerotruth=zeropred=0
    screen=[dict(ScreenIndex=j+1,ApplicableN=0,PredictedN=0,NearBoundaryN=0,_error=[],_log=[],_near=[],_cover=[]) for j in range(width)]
    for i in range(n):
        estimates=[];q=1.;feasible=True;predicted=True;control=max((j for j in range(width) if app[i][j]),key=lambda j:truth[i][j])
        for j in range(width):
            if not app[i][j]:estimates.append(NAN);continue
            t=truth[i][j];m=mu[i][j];s=sd[i][j];known=math.isfinite(base[i][j]);learned=stage[j]>0
            if known:m=math.log1p(base[i][j])-math.log(2);s=0.;knownn+=1
            estimate=max(math.exp(m+math.log(2))-1,0);estimates.append(estimate);err=abs(estimate-t)
            covered=m-1.95996398454005*s<=math.log1p(t)-math.log(2)<=m+1.95996398454005*s
            p=.5*math.erfc(m/max(s,1e-12)/math.sqrt(2))
            if known:p=float(base[i][j]<=1+1e-10)
            q*=p;feasible=feasible and t<=1+1e-10;predicted=predicted and m<=0
            allerrors.append(err);screen[j]['ApplicableN']+=1;screen[j]['_error'].append(err)
            if learned:
                errors.append(err);covers.append(covered);screen[j]['PredictedN']+=1;screen[j]['_cover'].append(covered)
                zerotruth+=t==0
                if t>0:
                    positive+=1;zeropred+=estimate==0;le=abs(math.log(max(estimate,sys.float_info.min))-math.log(t));logs.append(le);screen[j]['_log'].append(le)
                if 1/1.1<=t<=1.1:
                    nearerrors.append(err);screen[j]['NearBoundaryN']+=1;screen[j]['_near'].append(err)
        ce=abs(estimates[control]-truth[i][control]);critical.append(ce)
        if 1/1.1<=truth[i][control]<=1.1:nearcritical.append(ce)
        scores.append(q);targets.append(feasible);hard.append(predicted)
    tp=sum(p and t for p,t in zip(hard,targets));fp=sum(p and not t for p,t in zip(hard,targets))
    fn=sum(not p and t for p,t in zip(hard,targets));tn=sum(not p and not t for p,t in zip(hard,targets))
    result=dict(Candidates=n,ApplicableCells=len(allerrors),PredictedCells=len(errors),KnownExactCells=knownn,
      RatioMAE=mean(errors),AllApplicableRatioMAE=mean(allerrors),PositiveLogMAE=mean(logs),PositiveLogCells=positive,
      CriticalRatioMAE=mean(critical),NearBoundaryRatioMAE=mean(nearerrors),NearBoundaryCells=len(nearerrors),
      NearFeasibleDesigns=len(nearcritical),NearFeasibleCriticalMAE=mean(nearcritical),TP=tp,FP=fp,FN=fn,TN=tn,
      FeasibleCount=sum(targets),InfeasibleCount=n-sum(targets),Precision=div(tp,tp+fp),Recall=div(tp,tp+fn),FPR=div(fp,fp+tn),
      Brier=mean((q-t)**2 for q,t in zip(scores,targets)),Coverage95=mean(covers),PredictedFeasibleCount=sum(hard),
      ObservedZeroResponseCells=zerotruth,PredictedZeroForPositiveTruth=zeropred)
    for row in screen:
        for out,raw in [('RatioMAE','_error'),('PositiveLogMAE','_log'),('NearBoundaryRatioMAE','_near'),('Coverage95','_cover')]:row[out]=mean(row.pop(raw))
    calibration=[]
    for k in range(5):
        lower=k/5;upper=(k+1)/5;use=[i for i,q in enumerate(scores) if lower<=q and (q<upper or k==4 and q<=upper)]
        calibration.append(dict(Bin=k+1,Lower=lower,Upper=upper,N=len(use),FeasibleN=sum(targets[i] for i in use),MeanScore=mean(scores[i] for i in use),ObservedFraction=mean(targets[i] for i in use)))
    return result,screen,calibration

def audit_transfer(a,prepared,transfer,data,draws):
    transfer=Path(transfer);runpath=transfer/'run_report.json';run=a.json(runpath)
    a.check(run['Pass'] and run['Fits']==6 and run['TestFamilies']==16 and run['TargetTestCandidates']==128,'Complete transfer gate')
    C=data['C'];truth=data['truth'];stored=data['stored'];ids=data['ids'];families=data['families'];topology=data['topology'];app=data['app'];base=data['base'];stage=data['stage']
    lookup={v:i for i,v in enumerate(ids)};plan=a.csv(Path(prepared)/'transfer_plan.csv')
    prep=a.json(Path(prepared)/'preparation_report.json');a.equal(a.bind(Path(prepared)/'transfer_plan.csv'),prep['TransferPlanSHA256'],'Transfer plan identity')
    a.equal(len(plan),160,'Transfer plan size');a.equal(len({r['ID'] for r in plan}),160,'Unique transfer plan candidates')
    for r in plan:
        i=lookup[r['ID']];a.check(data['search'][i] and not data['test'][i],'All training labels outside held-out families')
        a.equal(r['Family'],families[i],'Plan family binding');a.equal(r['Topology'],topology[i],'Plan topology binding')
        a.equal(r['ConnectionPackage'],data['packages'][i],'Plan candidate connection-package binding')
    source=[lookup[r['ID']] for r in plan if r['Role']=='source'];adaptrows=[r for r in plan if r['Role']=='adaptation']
    a.check(len(source)==96 and len(set(source))==96 and len(adaptrows)==64,'Fixed source/adaptation label counts')
    sourcefamilies={families[i] for i in source};adaptfamilies={r['Family'] for r in adaptrows}
    a.check(len(sourcefamilies)==24 and len(adaptfamilies)==8 and not sourcefamilies&adaptfamilies,'Source/adaptation whole-family independence')
    for form in ['N','V','X2','X3']:
        for package in ['B00','B10','B01','B11']:
            a.equal(sum(r['Role']=='source' and r['Topology']==form and r['ConnectionPackage']==package for r in plan),6,'Balanced source form/package cells')
    for r in plan:
        order=int(r['FamilyOrder']);form=r['Topology'];package=r['ConnectionPackage']
        if r['Role']=='source':
            a.check(1<=order<=24 and form in ['N','V','X2','X3'],'Source allocation range')
            a.equal(package,['B00','B10','B01','B11'][(order-1+['N','V','X2','X3'].index(form))%4],'Cyclic source package rule')
        else:a.check(r['Role']=='adaptation' and 1<=order<=8 and form in ['X1','Lambda'],'Target allocation range')
    for order in range(1,9):
        group=[r for r in adaptrows if int(r['FamilyOrder'])==order]
        a.check(len(group)==8 and len({r['Family'] for r in group})==1 and {(r['Topology'],r['ConnectionPackage']) for r in group}=={(t,p) for t in ['X1','Lambda'] for p in ['B00','B10','B01','B11']},'All target-form/package labels in each adaptation family')
    test=[i for i in range(len(ids)) if data['test'][i] and topology[i] in ('X1','Lambda')];testfamilies=sorted({families[i] for i in test})
    a.check(len(test)==128 and len(testfamilies)==16 and not set(test)&set(source),'Fixed target test denominator')
    for family in testfamilies:a.equal(sum(families[i]==family for i in test),8,'Eight target candidates per held-out family')
    table=a.index(a.csv(transfer/'metrics.csv'),['Mode','AdaptationFamilies']);a.equal(len(table),6,'Six metric rows')
    graph=a.index(a.csv(transfer/'graph_metrics.csv'),['Mode','AdaptationFamilies','TargetGraph']);a.equal(len(graph),12,'Twelve graph rows')
    familytable=a.index(a.csv(transfer/'family_metrics.csv'),['Mode','AdaptationFamilies','Family']);a.equal(len(familytable),96,'96 family rows')
    calculated={};costdecomposition=[];sourcecost=sum(sum(stored[i]) for i in source)
    for budget in [4,6,8]:
        adapt=[lookup[r['ID']] for r in adaptrows if int(r['FamilyOrder'])<=budget]
        a.equal(len(adapt),8*budget,'Equal target-label budget');a.equal(len({families[i] for i in adapt}),budget,'Adaptation-family denominator')
        a.check(len(set(adapt))==len(adapt) and not set(adapt)&set(test) and not set(adapt)&set(source),'Unique isolated target labels')
        targetcost=sum(sum(stored[i]) for i in adapt)
        for mode in ['target_only','source_and_target']:
            stem=f'{mode}_adapt{budget:02d}';path=transfer/(stem+'.mat');a.bind(path);p=load(path,['prediction'])['prediction']
            train=[int(x)-1 for x in vector(p['TrainingIDs'])];actualtest=[int(x)-1 for x in vector(p['TestIDs'])]
            a.check(train==(adapt if mode=='target_only' else source+adapt),'Identical target labels and declared source ordering')
            a.check(actualtest==test,'Identical 128 target-test candidates')
            mu=rows(p['mu']);sd=rows(p['sd']);a.check(len(mu)==128 and all(len(r)==16 for r in mu+sd),'Prediction dimensions')
            count=vector(p['Model']['ObservedCounts'])
            for j in range(16):a.equal(count[j],sum(app[i][j] for i in train) if stage[j]>0 else 0,'Model observed-label count')
            a.check(all(math.isfinite(x) for r in mu for x in r) and all(math.isfinite(x) and x>=0 for r in sd for x in r),'Finite posterior moments')
            tr=[truth[i] for i in test];ap=[app[i] for i in test];ba=[base[i] for i in test]
            m,screens,calibration=metrics(mu,sd,tr,ap,stage,ba);fit=scalar(p['FitElapsed_s']);a.check(fit>=0,'Measured fit elapsed')
            m.update(Mode=mode,AdaptationFamilies=budget,TargetLabels=8*budget,SourceLabels=0 if mode=='target_only' else 96,
              TrainingFamilies=budget+(24 if mode=='source_and_target' else 0),FitElapsed_s=fit,FullLabelStoredCost_s=targetcost+(sourcecost if mode=='source_and_target' else 0))
            a.row(table[(mode,str(budget))],m,'Transfer metrics')
            st=a.csv(transfer/(stem+'_screens.csv'));ct=a.csv(transfer/(stem+'_calibration.csv'));a.equal(len(st),16,'16 screen rows');a.equal(len(ct),5,'Five calibration bins')
            for x,y in zip(st,screens):a.row(x,y,'Per-screen metrics')
            for x,y in zip(ct,calibration):a.row(x,y,'Calibration')
            a.equal(sum(x['N'] for x in calibration),128,'Calibration full denominator')
            for form in ['X1','Lambda']:
                subset=[k for k,i in enumerate(test) if topology[i]==form]
                gm=metrics([mu[k] for k in subset],[sd[k] for k in subset],[tr[k] for k in subset],[ap[k] for k in subset],stage,[ba[k] for k in subset])[0]
                a.equal(len(subset),64,'Per-target-form test denominator');a.row(graph[(mode,str(budget),form)],gm,'Per-graph metrics')
            for family in testfamilies:
                subset=[k for k,i in enumerate(test) if families[i]==family]
                fm=metrics([mu[k] for k in subset],[sd[k] for k in subset],[tr[k] for k in subset],[ap[k] for k in subset],stage,[ba[k] for k in subset])[0]
                saved={k:fm[k] for k in ['RatioMAE','CriticalRatioMAE','Coverage95']};a.row(familytable[(mode,str(budget),family)],saved,'Family-cluster metrics')
                calculated[(mode,budget,family)]=saved
            costdecomposition.append(dict(Mode=mode,AdaptationFamilies=budget,TargetLabels=len(adapt),SourceLabels=len(train)-len(adapt),
              TargetFullLabelStoredCost_s=targetcost,SourceFullLabelStoredCost_s=sourcecost if mode=='source_and_target' else 0,
              CombinedFullLabelStoredCost_s=m['FullLabelStoredCost_s'],MeasuredFitElapsed_s=fit,TestFamilies=16,TestCandidates=128))
        a.equal(float(table[('source_and_target',str(budget))]['FullLabelStoredCost_s'])-float(table[('target_only',str(budget))]['FullLabelStoredCost_s']),sourcecost,'Source cost identity')
    intervals=a.csv(transfer/'paired_family_intervals.csv');a.equal(len(intervals),9,'Nine H3 intervals')
    a.check(set(a.index(intervals,['AdaptationFamilies','Metric']))=={(str(b),m) for b in [4,6,8] for m in ['RatioMAE','CriticalRatioMAE','Coverage95']},'Unique complete H3 interval keys')
    for row in intervals:
        budget=int(row['AdaptationFamilies']);metric=row['Metric'];delta=[calculated[('target_only',budget,f)][metric]-calculated[('source_and_target',budget,f)][metric] for f in testfamilies]
        point,lo,hi=paired_interval(delta,draws[16]);a.row(row,dict(TestFamilies=16,AllDefined=all(math.isfinite(x) for x in delta),TargetOnlyMinusSourceTarget=point,Lower95=lo,Upper95=hi),'Paired whole-family interval')
    return dict(TransferRunReportSHA256=a.bind(runpath),Fits=6,TestFamilies=16,TestCandidates=128,SourceLabels=96,PairedFamilyIntervals=9),costdecomposition
