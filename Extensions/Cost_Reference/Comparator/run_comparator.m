function report=run_comparator(mode)
root=fileparts(fileparts(mfilename('fullpath')));mode=string(mode);assert(ismember(mode,["smoke","formal"]));
addpath(fullfile(root,'Code','Analysis','Core'),'-begin');addpath(fullfile(root,'Code','Analysis','GP'),'-begin');
maxNumCompThreads(2);clock=tic;binding=analysis_read_json(fullfile(root,'Protocol','source_binding.json'));
verify(root,binding.Files);identity=analysis_bootstrap();
dependencies=analysis_read_json(fullfile(root,'Protocol','input_and_dependency_manifest.json'));verify(root,dependencies.Files);
out=fullfile(root,'Results',char(mode));assert(~isfolder(out),'Comparator:Overwrite','Output exists');mkdir(out);
contracts=test_dpof_contracts();analysis_write_json_new(fullfile(out,'algebra_contracts.json'),contracts);
if mode=="formal"
 smoke=analysis_read_json(fullfile(root,'Results','smoke','run_report.json'));assert(smoke.Pass&&smoke.ReferenceIdentityPass);
 assert(strcmp(smoke.SourceBindingSHA256,analysis_hash_file(fullfile(root,'Protocol','source_binding.json'))));
end
P=analysis_load_options(fullfile(root,'Data','Analysis','configuration.json'));
S=load(fullfile(root,'Data','Analysis','Prepared','catalogue','catalogue.mat'),'C');C=S.C;
S=load(fullfile(root,'Data','Analysis','Prepared','vault','sealed_vault.mat'),'truth','stageCosts');truth=S.truth;stageCosts=S.stageCosts;
analysis_validate_catalogue(C);assert(sum(C.DiscoveryMask)==768&&sum(C.TestMask)==384);
feasible=all(truth<=1+1e-10|~C.Applicable,2)&C.DiscoveryMask;optimum=min(C.Mass(feasible));
seeds=P.Seeds;if mode=="smoke",seeds=seeds(1);end
mkdir(fullfile(out,'trajectories'));mkdir(fullfile(out,'curves'));mkdir(fullfile(out,'queries'));
E={};W={};X={};K={};V={};R={};k=0;methods=["UpdatedARD","DPOF"];
for sn=1:numel(seeds)
 seed=seeds(sn);order=circshift(methods,[0,-mod(sn-1,2)]);initial=[];
 for pos=1:2
  method=order(pos);trajectoryClock=tic;stem=sprintf('%s_%d',method,seed);opts=P;
  opts.CheckpointPath=fullfile(out,'trajectories',[stem '_checkpoint.mat']);
  evaluator=analysis_make_replay_evaluator(C,truth,stageCosts);
  if method=="UpdatedARD",state=analysis_run_search(C,evaluator,method,seed,opts);
  else,state=dpof_run_search(C,evaluator,seed,opts);end
  assert(~any(state.NumericalFailure));
  if isempty(initial),initial=state.InitialIDs;else,assert(isequal(initial,state.InitialIDs));end
  if method=="UpdatedARD"
   old=load(fullfile(root,'Data','Reference',sprintf('UpdatedARD_%d.mat',seed)),'state');fields={'IDs','Y','Observed','Feasible','ExactInfeasible','NumericalFailure','BestMass_kg','MassOptimalityCertificate','StageCosts_s','Acquisition','InitialIDs'};
   for f=fields,assert(isequaln(state.(f{1}),old.state.(f{1})),'Comparator:ReferenceIdentity','Changed original trajectory %s field %s',stem,f{1});end
   R{end+1}=struct('Seed',seed,'Pass',true,'Fields',{fields},'ReferenceSHA256',analysis_hash_file(fullfile(root,'Data','Reference',sprintf('UpdatedARD_%d.mat',seed))));
  end
  save(fullfile(out,'trajectories',[stem '.mat']),'state','-v7');
  k=k+1;[E{k},curve]=analysis_cost_endpoints(state,optimum,P.CostCutoffs_s);
  reportingState=state;if method=="DPOF",reportingState.Method="UpdatedARD";end
  [X{k},K{k}]=analysis_exposure_and_cost(C,reportingState,P.CostCutoffs_s);X{k}.Method(:)=method;K{k}.Method(:)=method;
  V{k}=analysis_event_table(state,optimum,P.MassTolerance_kg);
  writetable(curve,fullfile(out,'curves',[stem '.csv']));
  q=(1:numel(state.IDs))';query=table(q,string(C.ID(state.IDs)),C.Mass(state.IDs),state.Feasible,state.ExactInfeasible,state.MassOptimalityCertificate,state.BestMass_kg,...
   state.StageCosts_s(:,1),state.StageCosts_s(:,2),state.StageCosts_s(:,3),state.StageCosts_s(:,4),state.SelectorElapsed_s,state.CumulativeQueryEquivalent_s,...
   'VariableNames',{'Query','CandidateID','Mass_kg','Feasible','ExactInfeasible','Certificate','BestMass_kg','Stage0_s','Stage1_s','Stage2_s','Stage3_s','SelectorElapsed_s','CompletedPaidCost_s'});
  writetable(query,fullfile(out,'queries',[stem '.csv']));
  W{k}=table(method,seed,pos,toc(trajectoryClock),'VariableNames',{'Method','Seed','ExecutionPosition','TrajectoryWallIncludingOutputWrites_s'});
  fprintf('COMPLETED %s %d of %d\n',stem,k,2*numel(seeds));
 end
end
endpoints=vertcat(E{:});writetable(endpoints,fullfile(out,'cost_endpoints.csv'));
writetable(vertcat(W{:}),fullfile(out,'trajectory_wall.csv'));writetable(vertcat(X{:}),fullfile(out,'label_exposure.csv'));
writetable(vertcat(K{:}),fullfile(out,'cost_components.csv'));writetable(vertcat(V{:}),fullfile(out,'first_events.csv'));
analysis_write_json_new(fullfile(out,'reference_identity.json'),struct('Pass',true,'Seeds',numel(seeds),'Checks',{R}));
if mode=="formal"
 draws=randi(RandStream('mt19937ar','Seed',P.BootstrapSeed),20,20,2000);writematrix(draws,fullfile(out,'bootstrap_indices.csv'));
 rows={};ii=0;
 for budget=P.CostCutoffs_s
  for metric=["NormalizedLoss","NormalizedLossAUC"]
   a=sortrows(endpoints(endpoints.Method=="UpdatedARD"&endpoints.Budget_s==budget,:),'Seed');b=sortrows(endpoints(endpoints.Method=="DPOF"&endpoints.Budget_s==budget,:),'Seed');
   assert(isequal(a.Seed,b.Seed));delta=a.(metric)-b.(metric);assert(all(isfinite(delta)));
   means=sort(mean(delta(draws),1));ci=interp1(1:2000,means,1+[.025 .975]*1999);
   ii=ii+1;rows{ii}=table("UpdatedARD","DPOF",budget,metric,20,mean(delta),ci(1),ci(2),sum(delta<0),sum(delta==0),sum(delta>0),...
    'VariableNames',{'Method','Comparator','Budget_s','Metric','PairedSeeds','MeanDifference','Lower95','Upper95','UpdatedLower','Ties','UpdatedHigher'});
  end
 end
 writetable(vertcat(rows{:}),fullfile(out,'paired_contrasts.csv'));
end
verify(root,binding.Files);verify(root,dependencies.Files);
report=struct('Pass',true,'Mode',mode,'Methods',methods,'SeedN',numel(seeds),'Trajectories',k,'ReferenceIdentityPass',true,...
 'NewFESolves',0,'Exploratory',true,'Preregistered',false,'SearchCandidates',sum(C.DiscoveryMask),'TestCandidates',sum(C.TestMask),...
 'SearchFeasibleCandidates',sum(feasible),'OracleMinimumMass_kg',optimum,'CommonPreparation_s',C.Preparation_s,...
 'MATLABVersion',version,'Release',version('-release'),'MaximumThreads',maxNumCompThreads,'LicenseMATLAB',logical(license('test','MATLAB')),...
 'SourceBindingSHA256',analysis_hash_file(fullfile(root,'Protocol','source_binding.json')),'ProtocolSHA256',analysis_hash_file(fullfile(root,'Protocol','prospective_protocol.json')),...
 'DependencyIdentity',identity,'Elapsed_s',toc(clock),'OriginalResultsReplaced',false,...
 'Scope','Paired fixed-prefix replay, current selector timing for both methods, original FE stored costs, zero new FE. DPOF adaptation, not full CBOB reproduction.');
analysis_write_json_new(fullfile(out,'run_report.json'),report);
end
function verify(root,files)
for i=1:numel(files),assert(strcmpi(analysis_hash_file(fullfile(root,files(i).Path)),files(i).SHA256),'Comparator:SHA','Changed dependency %s',files(i).Path);end
end
