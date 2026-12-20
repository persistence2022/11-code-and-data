function result=analysis_paired_seed_intervals(endpointTable,primaryBudget,bootstrapSeed,aucBudget)
                                                                       
if nargin<4,aucBudget=2700;end
methods=["FrozenARD","Random","Mass","UpdatedGeometry"];rng=RandStream('mt19937ar','Seed',bootstrapSeed);B=2000;
draw=randi(rng,20,20,B);rows=cell(numel(methods)*2,1);k=0;
for comparator=methods
 for metric=["NormalizedLoss","NormalizedLossAUC"]
  budget=primaryBudget;if metric=="NormalizedLossAUC",budget=aucBudget;end
  a=sortrows(endpointTable(endpointTable.Method=="UpdatedARD"&endpointTable.Budget_s==budget,:),'Seed');
  b=sortrows(endpointTable(endpointTable.Method==comparator&endpointTable.Budget_s==budget,:),'Seed');
  assert(height(a)==20&&isequal(a.Seed,(83001:83020)')&&isequal(a.Seed,b.Seed));
  delta=a.(metric)-b.(metric);point=NaN;ci=[NaN NaN];defined=all(isfinite(delta));
  if defined,point=mean(delta);means=sort(mean(delta(draw),1));ci=interp1(1:B,means,1+[.025 .975]*(B-1));end
  k=k+1;rows{k}=table("UpdatedARD",comparator,budget,metric,20,defined,point,ci(1),ci(2),...
   'VariableNames',{'Method','Comparator','Budget_s','Metric','PairedSeeds','AllDefined','MeanDifference','Lower95','Upper95'});
 end
end
result=vertcat(rows{:});
end
