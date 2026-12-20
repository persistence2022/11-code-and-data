function result=analysis_transfer_family_intervals(F,seed)
                                                                        
stream=RandStream('mt19937ar','Seed',seed);B=2000;draw=randi(stream,16,16,B);rows={};
for budget=[4 6 8]
 a=sortrows(F(F.Mode=="target_only"&F.AdaptationFamilies==budget,:),'Family');
 b=sortrows(F(F.Mode=="source_and_target"&F.AdaptationFamilies==budget,:),'Family');
 assert(height(a)==16&&isequal(a.Family,b.Family));
 for metric=["RatioMAE","CriticalRatioMAE","Coverage95"]
  delta=a.(metric)-b.(metric);point=NaN;ci=[NaN NaN];defined=all(isfinite(delta));
  if defined,point=mean(delta);values=sort(mean(delta(draw),1));ci=interp1(1:B,values,1+[.025 .975]*(B-1));end
  rows{end+1}=table(budget,metric,16,defined,point,ci(1),ci(2),...
   'VariableNames',{'AdaptationFamilies','Metric','TestFamilies','AllDefined','TargetOnlyMinusSourceTarget','Lower95','Upper95'});            
 end
end
result=vertcat(rows{:});
end
