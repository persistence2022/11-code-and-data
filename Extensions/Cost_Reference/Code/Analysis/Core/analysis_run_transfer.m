function report=analysis_run_transfer(C,truth,stageCosts,plan,P,newOutputDirectory)
                                                                                
assert(isfield(P,'FormalExecutionApproved')&&P.FormalExecutionApproved,'Analysis:Freeze','Formal transfer not approved');
assert(~isfield(P,'ImplementationIntegrationOnly')||~P.ImplementationIntegrationOnly,'Analysis:Integration','Formal entry rejects integration settings');
assert(isfield(P,'FrozenProtocolSHA256')&&strlength(string(P.FrozenProtocolSHA256))==64,'Analysis:Freeze','Missing frozen protocol binding');
identity=analysis_bootstrap();analysis_validate_catalogue(C);assert(~isfolder(newOutputDirectory),'Analysis:Overwrite','Existing output');
assert(isequal(P.AdaptationFamilies(:),[4;6;8]));
assert(isequal(size(truth),size(C.Applicable))&&all(isfinite(truth(C.Applicable))&truth(C.Applicable)>=0));
test=find(C.TestMask&ismember(string(C.Topology),["X1","Lambda"]));
assert(numel(unique(string(C.Family(test))))==16&&numel(test)==128);
sourceNames=plan.ID(plan.Role=="source");[ok,source]=ismember(sourceNames,string(C.ID));assert(all(ok)&&numel(source)==96);
assert(~any(C.TestMask(source))&&~any(ismember(string(C.Topology(source)),["X1","Lambda"])));
mkdir(newOutputDirectory);rows=cell(6,1);familyRows={};graphRows={};k=0;
for familyBudget=reshape(P.AdaptationFamilies,1,[])
 adaptNames=plan.ID(plan.Role=="adaptation"&plan.FamilyOrder<=familyBudget);[ok,adapt]=ismember(adaptNames,string(C.ID));
 assert(all(ok)&&numel(adapt)==familyBudget*8&&~any(C.TestMask(adapt)));
 assert(isempty(intersect(unique(string(C.Family(source))),unique(string(C.Family(adapt))))));
 for mode=["target_only","source_and_target"]
  ids=adapt;if mode=="source_and_target",ids=[source;adapt];end
  Y=truth(ids,:);Y(~C.Applicable(ids,:))=NaN;Y(:,C.ScreenStage==0)=NaN;timer=tic;
  [relative,tuning]=gp_tune_partial_ard(C.FAugmented(ids,:),C.Topology(ids),Y,C.Family(ids),P.GPOptions);
  [mu,sd,model]=gp_partial_gp(C.FAugmented(ids,:),C.Topology(ids),Y,C.FAugmented(test,:),C.Topology(test),relative,P.GPOptions);
  elapsed=toc(timer);
  [metric,screen,calibration]=gp_prediction_metrics(mu,sd,truth(test,:),C.Applicable(test,:),C.ScreenStage,C.BaseRatio(test,:));
  metric.Mode=mode;metric.AdaptationFamilies=familyBudget;metric.TargetLabels=numel(adapt);metric.SourceLabels=numel(ids)-numel(adapt);
  metric.TrainingFamilies=numel(unique(string(C.Family(ids))));metric.FitElapsed_s=elapsed;metric.FullLabelStoredCost_s=sum(stageCosts(ids,:),'all');
  k=k+1;rows{k}=struct2table(metric);stem=sprintf('%s_adapt%02d',mode,familyBudget);
  for graph=["X1","Lambda"]
   use=string(C.Topology(test))==graph;gm=gp_prediction_metrics(mu(use,:),sd(use,:),truth(test(use),:),C.Applicable(test(use),:),C.ScreenStage,C.BaseRatio(test(use),:));
   gm.Mode=mode;gm.AdaptationFamilies=familyBudget;gm.TargetGraph=graph;
   graphRows{end+1}=struct2table(gm);            
  end
  prediction=struct('TrainingIDs',ids,'TestIDs',test,'mu',mu,'sd',sd,'RelativeLengths',relative,'Tuning',tuning,'Model',model,'FitElapsed_s',elapsed);
  save(fullfile(newOutputDirectory,stem+".mat"),'prediction','-v7');
  writetable(screen,fullfile(newOutputDirectory,stem+"_screens.csv"));writetable(calibration,fullfile(newOutputDirectory,stem+"_calibration.csv"));
  families=unique(string(C.Family(test)));
  for f=reshape(families,1,[])
   use=string(C.Family(test))==f;fm=gp_prediction_metrics(mu(use,:),sd(use,:),truth(test(use),:),C.Applicable(test(use),:),C.ScreenStage,C.BaseRatio(test(use),:));
   familyRows{end+1}=table(mode,familyBudget,f,fm.RatioMAE,fm.CriticalRatioMAE,fm.Coverage95,...
    'VariableNames',{'Mode','AdaptationFamilies','Family','RatioMAE','CriticalRatioMAE','Coverage95'});            
  end
 end
end
writetable(vertcat(rows{:}),fullfile(newOutputDirectory,'metrics.csv'));
writetable(vertcat(graphRows{:}),fullfile(newOutputDirectory,'graph_metrics.csv'));
F=vertcat(familyRows{:});writetable(F,fullfile(newOutputDirectory,'family_metrics.csv'));
intervals=analysis_transfer_family_intervals(F,P.BootstrapSeed);writetable(intervals,fullfile(newOutputDirectory,'paired_family_intervals.csv'));
report=struct('Pass',true,'FrozenProtocolSHA256',P.FrozenProtocolSHA256,'DependencyIdentity',identity,'SourceLabels',96,'AdaptationFamilyBudgets',P.AdaptationFamilies,'TestFamilies',16,...
 'TargetTestCandidates',128,'Fits',6,'FixedTestNeverTrained',true,'Scope','Controlled full-label target-only/source+target comparison; source cost retained');
analysis_write_json_new(fullfile(newOutputDirectory,'run_report.json'),report);
end
