function report=test_analysis_reporting_contracts(newOutputDirectory)
                                                                             
assert(~isfolder(newOutputDirectory));mkdir(newOutputDirectory);
s=struct('Method','UpdatedARD','Seed',1,'CumulativeQueryEquivalent_s',[100;300;2800],...
 'BestMass_kg',[NaN;100.5;100],'CommonPreparation_s',50,'MassOptimalityCertificate',[false;false;true],...
 'MaximumQueryBudget',120,'CostCutoffs_s',[900 1800 2700],'StopReason','cost_budget');
e=analysis_event_table(s,100,1e-7);assert(e.Found(1)&&e.Found(2)&&e.QueryIndex(2)==2);
assert(~e.Found(3)&&~e.Found(4)&&all(isnan(e.FirstCompletedPaidCost_s(3:4))));
assert(all(e.FoundInExecutedTrajectory)&&e.FirstExecutedPaidCost_s(3)==2800&&all(e.TerminalSpent_s==2800));
[t,~]=analysis_cost_endpoints(s,100,[900 1800 2700]);assert(all(t.WithinOnePercentOptimalMass)&&all(t.VerifiedMass_kg==100.5));
e=analysis_event_table(s,NaN,1e-7);assert(~any(e.EventReferenceDefined(2:3))&&~any(e.Found(2:3)));
n=15;s.IDs=(1:n)';s.Y=repmat([.5 .6 NaN .8],n,1);s.Y(14:15,3)=.9;s.CumulativeQueryEquivalent_s=(100:100:1500)';
s.StageCosts_s=repmat([1 2 3 4],n,1);s.SelectorElapsed_s=ones(n,1);s.CommonPreparation_s=50;
C=struct('ScreenStage',[0 1 2 3],'ScreenNames',["base";"static";"joint";"buckling"],...
 'Applicable',true(n,4),'PreparationStage0_s',40,'PreparationFeatures_s',10);
[x,c]=analysis_exposure_and_cost(C,s,1500);assert(x.AvailableTrainingLabelN(3)==2&&x.PosteriorTrainingLabelNAtLastSelection(3)==1);
assert(x.AvailableTrainingLabelN(1)==0&&c.CompletedCostTotal_s==200);
s.Method='FrozenARD';[x,~]=analysis_exposure_and_cost(C,s,1500);assert(x.PosteriorTrainingLabelNAtLastSelection(3)==0);
s.Method='Mass';[x,~]=analysis_exposure_and_cost(C,s,1500);assert(all(x.PosteriorTrainingLabelNAtLastSelection==0));
report=struct('Pass',true,'ImplementationOnly',true,'NewFESolves',0,'NewFits',0,...
 'Checks',{{'1pct completed-call event','nonhit time undefined','overshoot retained separately',...
 'undefined oracle targets','available versus posterior-used labels','frozen initial posterior exposure','exact cost decomposition'}});
analysis_write_json_new(fullfile(newOutputDirectory,'report.json'),report);
end
