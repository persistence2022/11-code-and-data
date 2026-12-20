function events=analysis_event_table(state,oracleMinimumMass,massTolerance)
                                                                              
time=state.CumulativeQueryEquivalent_s(:);mass=state.BestMass_kg(:);cap=max(state.CostCutoffs_s);
ref=isfinite(oracleMinimumMass)&&oracleMinimumMass>0;within=time<=cap;last=find(within,1,'last');admissibleSpent=0;
if state.CommonPreparation_s<=cap,admissibleSpent=state.CommonPreparation_s;end
if ~isempty(last),admissibleSpent=time(last);end
flags=false(numel(time),4);flags(:,1)=isfinite(mass);flags(:,4)=state.MassOptimalityCertificate;
if ref,flags(:,2)=isfinite(mass)&mass<=1.01*oracleMinimumMass;flags(:,3)=isfinite(mass)&mass<=oracleMinimumMass+massTolerance;end
names=["first_feasible","first_within_1pct","first_optimum","first_certification"];rows=cell(4,1);
for j=1:4
 q=find(flags(:,j)&within,1);found=~isempty(q);eventTime=NaN;eventQuery=NaN;
 if found,eventTime=time(q);eventQuery=q;end
 anyq=find(flags(:,j),1);executedFound=~isempty(anyq);executedTime=NaN;executedQuery=NaN;
 if executedFound,executedTime=time(anyq);executedQuery=anyq;end
 definition=true;if ismember(j,[2 3]),definition=ref;end
 rows{j}=table(string(state.Method),state.Seed,names(j),definition,found,eventTime,eventQuery,...
  executedFound,executedTime,executedQuery,time(end),admissibleSpent,cap,state.MaximumQueryBudget,numel(time),string(state.StopReason),...
  'VariableNames',{'Method','Seed','Event','EventReferenceDefined','Found','FirstCompletedPaidCost_s','QueryIndex',...
  'FoundInExecutedTrajectory','FirstExecutedPaidCost_s','FirstExecutedQueryIndex','TerminalSpent_s',...
  'LastBudgetAdmissibleSpent_s','CostCap_s','QueryCap','ExecutedQueries','StopReason'});
end
events=vertcat(rows{:});
end
