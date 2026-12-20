function audit=analysis_validate_observation(E,C,index)
                                                                         
fields={'ID','Ratio','Observed','Applicable','CompletedStage','StageCost_s','MeasuredWall_s','NumericalFailure'};
assert(all(isfield(E,fields)),'Analysis:OracleContract','Evaluator result is incomplete');
assert(strcmp(string(E.ID),string(C.ID(index))));
ratio=reshape(E.Ratio,1,[]);observed=logical(reshape(E.Observed,1,[]));app=logical(reshape(E.Applicable,1,[]));
assert(isequal(size(ratio),size(observed),size(app),size(C.Applicable(index,:))));
assert(isequal(app,logical(C.Applicable(index,:))),'Analysis:Applicability','Evaluator applicability changed');
assert(all(isfinite(ratio(observed&app))&ratio(observed&app)>=0));
assert(all(isnan(ratio(~observed&app))),'Analysis:Leakage','Unexecuted applicable labels must be NaN');
assert(ismember(E.CompletedStage,0:3));
assert(~any(observed&app&C.ScreenStage>E.CompletedStage));
assert(numel(E.StageCost_s)==4&&all(isfinite(E.StageCost_s)&E.StageCost_s>=0));
assert(isfinite(E.MeasuredWall_s)&&E.MeasuredWall_s>=0&&isscalar(E.NumericalFailure));
if ~E.NumericalFailure
 assert(all(observed(app&C.ScreenStage<=E.CompletedStage)),'Analysis:Prefix','Successful stage is missing a required label');
 assert(all(E.StageCost_s((0:3)>E.CompletedStage)==0),'Analysis:Cost','Unexecuted stage has paid computation cost');
end
knownFail=~E.NumericalFailure&&any(observed&app&ratio>1+1e-10);
feasible=~E.NumericalFailure&&all(~app|(observed&ratio<=1+1e-10));
audit=struct('KnownInfeasible',knownFail,'CertifiedFeasible',feasible,'NumericalFailure',logical(E.NumericalFailure));
end
