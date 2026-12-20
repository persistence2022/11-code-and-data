function evaluator=analysis_make_replay_evaluator(C,truth,storedStageCosts)
                                                                           
assert(isequal(size(truth),size(C.Applicable)));
assert(all(isfinite(truth(C.Applicable))&truth(C.Applicable)>=0));
assert(isequal(size(storedStageCosts),[numel(C.ID) 4])&&all(isfinite(storedStageCosts)&storedStageCosts>0,'all'));
evaluator=@evaluate;
function E=evaluate(i)
 timer=tic;assert(isscalar(i)&&C.DiscoveryMask(i)&&~C.TestMask(i));
 app=C.Applicable(i,:);ratio=nan(size(app));observed=false(size(app));cost=zeros(1,4);completed=0;
 for stage=0:3
  at=C.ScreenStage==stage;ratio(at)=truth(i,at);observed(at)=true;cost(stage+1)=storedStageCosts(i,stage+1);completed=stage;
  if any(observed&app&ratio>1+1e-10),break;end
 end
 E=struct('ID',string(C.ID(i)),'Ratio',ratio,'Observed',observed,'Applicable',app,...
  'CompletedStage',completed,'StageCost_s',cost,'MeasuredWall_s',toc(timer),'NumericalFailure',false,...
  'EvaluationMode','sealed_stored_prefix_replay');
end
end
