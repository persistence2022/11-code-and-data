function [rows,curve]=analysis_cost_endpoints(state,oracleMinimumMass,cutoffs)
                                                               
                                                               
times=state.CumulativeQueryEquivalent_s(:);best=state.BestMass_kg(:);
assert(all(isfinite(times))&&all(diff(times)>=0)&&numel(times)==numel(best));
validReference=isfinite(oracleMinimumMass)&&oracleMinimumMass>0;
loss=nan(size(best));
if validReference
 loss(:)=1;have=isfinite(best);assert(all(best(have)>=oracleMinimumMass-1e-7));
 loss(have)=max(0,1-oracleMinimumMass./best(have));
end
curve=table(times,best,loss,'VariableNames',{'CompletedPaidCost_s','VerifiedBestMass_kg','NormalizedLoss'});
allRows=cell(numel(cutoffs),1);
for k=1:numel(cutoffs)
 cap=cutoffs(k);idx=find(times<=cap,1,'last');mass=NaN;queries=0;spent=0;
 if state.CommonPreparation_s<=cap,spent=state.CommonPreparation_s;end
 certificate=false;value=NaN;if validReference,value=1;end
 if ~isempty(idx)
  mass=best(idx);queries=idx;spent=times(idx);value=loss(idx);
  certificate=state.MassOptimalityCertificate(idx);
 end
                                                                            
 auc=NaN;
 if validReference
  cursor=0;held=1;area=0;
  for i=1:numel(times)
   if times(i)>cap,break;end
   area=area+(times(i)-cursor)*held;cursor=times(i);held=loss(i);
  end
  auc=(area+(cap-cursor)*held)/cap;
 end
 crossing=find(times>cap,1,'first');overshoot=0;
 if ~isempty(crossing),overshoot=times(crossing)-cap;end
 nearOptimal=validReference&&isfinite(mass)&&mass<=1.01*oracleMinimumMass;
 allRows{k}=table(string(state.Method),state.Seed,cap,validReference,isfinite(mass),nearOptimal,mass,value,auc,...
  queries,spent,certificate,overshoot,string(state.StopReason),...
  'VariableNames',{'Method','Seed','Budget_s','OracleReferenceDefined','HasVerifiedFeasible','WithinOnePercentOptimalMass','VerifiedMass_kg',...
  'NormalizedLoss','NormalizedLossAUC','CompletedQueries','LastCompletedPaidCost_s','MassCertificate',...
  'FirstCrossingOvershoot_s','StopReason'});
end
rows=vertcat(allRows{:});
end
