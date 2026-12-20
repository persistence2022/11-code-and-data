function [summary,joint]=analysis_summarize_endpoints(T)
                                                                                 
methods=unique(T.Method,'stable');budgets=unique(T.Budget_s);rows={};pairs={};
for method=reshape(methods,1,[])
 for cap=reshape(budgets,1,[])
  q=T(T.Method==method&T.Budget_s==cap,:);assert(height(q)==20);
  mass=q.VerifiedMass_kg(q.HasVerifiedFeasible);n=numel(mass);
  rows{end+1}=table(method,cap,20,n,n/20,sum(q.WithinOnePercentOptimalMass),mean(q.WithinOnePercentOptimalMass),...
   mean(mass),median(mass),mean(q.NormalizedLoss),mean(q.NormalizedLossAUC),...
   mean(q.LastCompletedPaidCost_s),mean(q.CompletedQueries),sum(q.MassCertificate),...
   'VariableNames',{'Method','Budget_s','Seeds','FeasibleReturns','FeasibleReturnRate','WithinOnePercentReturns','WithinOnePercentRate','MeanConditionalMass_kg',...
   'MedianConditionalMass_kg','MeanLoss','MeanNormalizedAUC','MeanLastCompletedPaidCost_s','MeanCompletedQueries','Certificates'});            
 end
end
for comparator=reshape(methods(methods~="UpdatedARD"),1,[])
 for cap=reshape(budgets,1,[])
  a=sortrows(T(T.Method=="UpdatedARD"&T.Budget_s==cap,:),'Seed');b=sortrows(T(T.Method==comparator&T.Budget_s==cap,:),'Seed');
  assert(isequal(a.Seed,b.Seed));af=a.HasVerifiedFeasible;bf=b.HasVerifiedFeasible;both=af&bf;
  delta=a.VerifiedMass_kg(both)-b.VerifiedMass_kg(both);
  pairs{end+1}=table("UpdatedARD",comparator,cap,20,sum(~af&~bf),sum(af&~bf),sum(~af&bf),sum(both),mean(delta),...
   'VariableNames',{'Method','Comparator','Budget_s','PairedSeeds','NeitherFeasible','OnlyMethodFeasible',...
   'OnlyComparatorFeasible','BothFeasible','MeanMassDifferenceBothFeasible_kg'});            
 end
end
summary=vertcat(rows{:});joint=vertcat(pairs{:});
end
