function report=analysis_portable_smoke(root,C,truth,costs,P,newOutputDirectory)
                                                                                 
assert(~isfolder(newOutputDirectory));mkdir(newOutputDirectory);timer=tic;
checks=struct('Name',{},'Pass',{},'MaxAbsoluteError',{});seed=83001;
for method=["FrozenARD","UpdatedARD"]
 evaluator=analysis_make_replay_evaluator(C,truth,costs);state=analysis_run_search(C,evaluator,method,seed,P);
 source=fullfile(root,'Results','Analysis','Search','trajectories',sprintf('%s_%d.mat',method,seed));a=load(source,'state');expected=a.state;
 names={'IDs','InitialIDs','Y','Observed','Feasible','ExactInfeasible','NumericalFailure','BestMass_kg','MassOptimalityCertificate','StageCosts_s'};
 for k=1:numel(names),f=names{k};assert(isequaln(state.(f),expected.(f)),'Analysis:Smoke','Different %s/%s',method,f);checks(end+1)=struct('Name',char(method+"/"+f),'Pass',true,'MaxAbsoluteError',0);end            
 assert(state.StopReason==expected.StopReason);
                                                                          
                                                                           
 timingMatched=state;timingMatched.SelectorElapsed_s=expected.SelectorElapsed_s;
 timingMatched.CumulativeQueryEquivalent_s=C.Preparation_s+cumsum(sum(state.StageCosts_s(:,2:4),2)+expected.SelectorElapsed_s(:));
 feasible=C.DiscoveryMask&all(truth<=1+1e-10|~C.Applicable,2);opt=min(C.Mass(feasible));
 [e,curve]=analysis_cost_endpoints(timingMatched,opt,P.CostCutoffs_s);[old,~]=analysis_cost_endpoints(expected,opt,P.CostCutoffs_s);
 numeric={'NormalizedLoss','NormalizedLossAUC','CompletedQueries','VerifiedMass_kg','LastCompletedPaidCost_s'};
 for k=1:numel(numeric),f=numeric{k};x=e.(f);y=old.(f);valid=isfinite(x)&isfinite(y);er=max([0;abs(x(valid)-y(valid))]);assert(isequal(isnan(x),isnan(y))&&er<1e-9);checks(end+1)=struct('Name',char(method+"/accounting/"+f),'Pass',true,'MaxAbsoluteError',er);end            
 save(fullfile(newOutputDirectory,method+"_current_timing.mat"),'state','-v7');writetable(curve,fullfile(newOutputDirectory,method+"_reference_timing_curve.csv"));
end
a=load(fullfile(root,'Results','Analysis','Search','trajectories','UpdatedARD_83001.mat'),'state');teacher=a.state;test=find(C.TestMask);fits=0;
for q=[12 48 120]
 ids=teacher.IDs(1:q);Y=teacher.Y(1:q,:);Y(:,C.ScreenStage==0)=NaN;
 for mode=["shared_basic37","shared_plus_derived49"]
  F=C.FGeometry;if mode=="shared_plus_derived49",F=C.FAugmented;end
  [relative,~]=gp_tune_partial_ard(F(ids,:),C.Topology(ids),Y,C.Family(ids),P.GPOptions);
  [mu,sd,model]=gp_partial_gp(F(ids,:),C.Topology(ids),Y,F(test,:),C.Topology(test),relative,P.GPOptions);fits=fits+1;
  path=fullfile(root,'Results','Analysis','CommonPrefix','predictions',sprintf('%s_%d_q%d.mat',mode,seed,q));a=load(path,'prediction');v=a.prediction;
  assert(isequal(ids,v.TrainingIDs)&&isequal(test,v.TestIDs)&&isequaln(Y,v.TrainingY));
  er=max([abs(mu-v.mu);abs(sd-v.sd)],[],'all');assert(er<1e-11,'Analysis:Smoke','Changed GP prediction');
  assert(isequal(model.ObservedCounts,v.Model.ObservedCounts));checks(end+1)=struct('Name',char(mode+"/q"+q),'Pass',true,'MaxAbsoluteError',er);            
 end
end
report=struct('Pass',true,'Scope','Two predetermined complete replay trajectories and six common-prefix fits, all on accepted used data',...
 'Seed',seed,'Methods',["FrozenARD","UpdatedARD"],'TrajectoriesRecomputed',2,'ReferenceTrajectories',100,...
 'FitsRecomputed',fits,'ReferenceCommonPrefixFits',120,'CommonPrefixQueries',[12 48 120],...
 'NewFESolves',0,'ReferenceCostsUsedOnlyForAccountingComparison',true,'NewSelectorTimingStoredSeparately',true,...
 'Checks',checks,'Elapsed_s',toc(timer));analysis_write_json_new(fullfile(newOutputDirectory,'run_report.json'),report);
end
