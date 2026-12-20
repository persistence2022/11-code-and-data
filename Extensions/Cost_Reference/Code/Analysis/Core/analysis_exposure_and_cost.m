function [exposure,cost]=analysis_exposure_and_cost(C,state,cutoffs)
                                                                            
erows=cell(numel(cutoffs)*numel(C.ScreenStage),1);crows=cell(numel(cutoffs),1);k=0;
for b=1:numel(cutoffs)
 cap=cutoffs(b);q=find(state.CumulativeQueryEquivalent_s<=cap,1,'last');if isempty(q),q=0;end
 shared0=0;sharedFeatures=0;stages=zeros(1,3);selector=0;
 if state.CommonPreparation_s<=cap,shared0=C.PreparationStage0_s;sharedFeatures=C.PreparationFeatures_s;end
 if q>0,stages=sum(state.StageCosts_s(1:q,2:4),1);selector=sum(state.SelectorElapsed_s(1:q));end
 ids=state.IDs(1:q);
 for s=1:numel(C.ScreenStage)
  k=k+1;nObserved=sum(isfinite(state.Y(1:q,s)));nApplicable=sum(C.Applicable(ids,s));
  nTrain=nObserved;if C.ScreenStage(s)==0,nTrain=0;end
  nUsed=0;
  if q>12&&C.ScreenStage(s)>0
   if string(state.Method)=="FrozenARD",nUsed=sum(isfinite(state.Y(1:12,s)));
   elseif ismember(string(state.Method),["UpdatedARD","UpdatedGeometry"]),nUsed=sum(isfinite(state.Y(1:q-1,s)));end
  end
  erows{k}=table(string(state.Method),state.Seed,cap,q,string(C.ScreenNames(s)),C.ScreenStage(s),nApplicable,nObserved,nTrain,nUsed,...
   'VariableNames',{'Method','Seed','Budget_s','CompletedQueries','Screen','Stage','QueriedApplicableN','ObservedApplicableN','AvailableTrainingLabelN','PosteriorTrainingLabelNAtLastSelection'});
 end
 crows{b}=table(string(state.Method),state.Seed,cap,q,shared0,sharedFeatures,stages(1),stages(2),stages(3),selector,...
  shared0+sharedFeatures+sum(stages)+selector,'VariableNames',{'Method','Seed','Budget_s','CompletedQueries',...
  'CommonStoredStage0_s','CommonMeasuredFeatures_s','PaidStage1_s','PaidStage2_s','PaidStage3_s',...
  'SelectorAndTrainingElapsed_s','CompletedCostTotal_s'});
end
exposure=vertcat(erows{:});cost=vertcat(crows{:});
end
