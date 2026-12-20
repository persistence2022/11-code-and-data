function report=confirmation_run_benchmark(C,truth,storedStageCosts,P,newOutputDirectory)
                                                                            
benchmarkTimer=tic;
assert(isfield(P,'FormalExecutionApproved')&&P.FormalExecutionApproved,'Analysis:Freeze','Formal execution not approved');
assert(~isfield(P,'ImplementationIntegrationOnly')||~P.ImplementationIntegrationOnly,'Analysis:Integration','Formal entry rejects integration settings');
assert(isfield(P,'FrozenProtocolSHA256')&&strlength(string(P.FrozenProtocolSHA256))==64);
assert(~isfolder(newOutputDirectory),'Analysis:Overwrite','Existing output directory');
identity=analysis_bootstrap();analysis_validate_catalogue(C);maxNumCompThreads(2);
assert(isequal(string(P.Methods(:)),["Mass";"Random";"FrozenARD";"UpdatedARD";"UpdatedGeometry"]));
assert(isequal(P.Seeds(:),(83001:83020)')&&P.MaxQueries==120);
assert(isequal(P.CostCutoffs_s(:),[900;1800;2700]));
assert(isequal(size(truth),size(C.Applicable))&&all(isfinite(truth(C.Applicable))&truth(C.Applicable)>=0));
feasible=all(truth<=1+1e-10|~C.Applicable,2)&C.DiscoveryMask(:);optimum=NaN;
if any(feasible),optimum=min(C.Mass(feasible));end
mkdir(newOutputDirectory);mkdir(fullfile(newOutputDirectory,'trajectories'));mkdir(fullfile(newOutputDirectory,'curves'));
endpoints=cell(numel(P.Seeds)*numel(P.Methods),1);wallRows=endpoints;exposureRows=endpoints;costRows=endpoints;eventRows=endpoints;k=0;
methods=reshape(string(P.Methods),1,[]);
for seedIndex=1:numel(P.Seeds)
 seed=P.Seeds(seedIndex);executionOrder=circshift(methods,[0,-mod(seedIndex-1,numel(methods))]);
 commonInitial=[];
 for position=1:numel(executionOrder)
  method=executionOrder(position);trajectoryTimer=tic;
  stem=sprintf('%s_%d',method,seed);options=P;
  options.CheckpointPath=fullfile(newOutputDirectory,'trajectories',stem+"_checkpoint.mat");
  evaluator=analysis_make_replay_evaluator(C,truth,storedStageCosts);
  state=confirmation_run_search(C,evaluator,method,seed,options);
  if isempty(commonInitial),commonInitial=state.InitialIDs;else,assert(isequal(commonInitial,state.InitialIDs));end
  assert(~any(state.NumericalFailure),'Analysis:Numerical','Unaccepted numerical failure requires review');
  save(fullfile(newOutputDirectory,'trajectories',stem+".mat"),'state','-v7');
  [endpoint,curve]=analysis_cost_endpoints(state,optimum,P.CostCutoffs_s);k=k+1;endpoints{k}=endpoint;
  [exposureRows{k},costRows{k}]=analysis_exposure_and_cost(C,state,P.CostCutoffs_s);
  eventRows{k}=analysis_event_table(state,optimum,P.MassTolerance_kg);
  writetable(curve,fullfile(newOutputDirectory,'curves',stem+".csv"));
  wallRows{k}=table(method,seed,position,toc(trajectoryTimer),'VariableNames',...
   {'Method','Seed','ExecutionPosition','TrajectoryWallIncludingOutputWrites_s'});
 end
end
T=vertcat(endpoints{:});writetable(T,fullfile(newOutputDirectory,'cost_endpoints.csv'));
[summary,joint]=analysis_summarize_endpoints(T);
writetable(summary,fullfile(newOutputDirectory,'endpoint_summary.csv'));writetable(joint,fullfile(newOutputDirectory,'paired_feasibility_counts.csv'));
contrasts=analysis_paired_seed_intervals(T,P.PrimaryBudget_s,P.BootstrapSeed,P.AUCBudget_s);
writetable(contrasts,fullfile(newOutputDirectory,'paired_contrasts.csv'));
writetable(vertcat(wallRows{:}),fullfile(newOutputDirectory,'trajectory_wall.csv'));
writetable(vertcat(exposureRows{:}),fullfile(newOutputDirectory,'label_exposure.csv'));
writetable(vertcat(costRows{:}),fullfile(newOutputDirectory,'cost_components.csv'));
writetable(vertcat(eventRows{:}),fullfile(newOutputDirectory,'first_events.csv'));
report=struct('Pass',true,'FrozenProtocolSHA256',P.FrozenProtocolSHA256,'DependencyIdentity',identity,...
 'Methods',string(P.Methods),'SeedN',numel(P.Seeds),'Trajectories',k,'SearchCandidates',sum(C.DiscoveryMask),...
 'TestCandidates',sum(C.TestMask),'SearchFeasibleCandidates',sum(feasible),'OracleMinimumMass_kg',optimum,...
 'PrimaryContrast','UpdatedARD minus FrozenARD loss at 1800 s','NoNewFESolves',true,'BenchmarkWall_s',toc(benchmarkTimer),...
 'TimingScope','Benchmark entry through all trajectory and summary writes; final run_report write excluded. Trajectory wall includes its checkpoint/MAT/curve writes.',...
 'ExecutionOrder','Cyclic rotation by seed; each method occupies each execution position four times over twenty seeds',...
 'Scope','Sealed fixed-prefix replay using stored paid costs from the new formal FE runs plus measured replay selector elapsed; lookup time is not FE execution time');
analysis_write_json_new(fullfile(newOutputDirectory,'run_report.json'),report);
end
