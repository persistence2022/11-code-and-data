function report=run_confirmation(action,packageRoot,taskRoot)
                                                                             
maxNumCompThreads(2);t=tic;
addpath(fullfile(packageRoot,'Code','Computation'),'-begin');
addpath(fullfile(packageRoot,'Code','Computation','Library'),'-begin');
addpath(fullfile(packageRoot,'Code','Analysis','Core'),'-begin');
addpath(fullfile(packageRoot,'Code','Analysis','GP'),'-begin');
addpath(taskRoot,'-begin');
protocol=fullfile(taskRoot,'prospective_protocol.json');
switch string(action)
 case "generate"
  report=confirmation_generate_inputs(fullfile(taskRoot,'generator_configuration.json'),fullfile(taskRoot,'Inputs'),packageRoot);
  D=jsondecode(fileread(fullfile(taskRoot,'Inputs','designs.json')));
  C=struct('ID',string({D.id})','Family',string({D.family})','Topology',string({D.topology})',...
   'ConnectionPackage',string({D.connection_package})','PackageOrder',["B00","B10","B01","B11"],'TestMask',false(numel(D),1));
  for seed=83001:83020
   [ix,a]=confirmation_initial_ids(C,true(numel(D),1),seed);
   assert(sum(C.Topology(ix)=="X1")==6&&sum(C.Topology(ix)=="X2")==6);
   for p=C.PackageOrder,assert(sum(C.ConnectionPackage(ix)==p)==3);end
   assert(a.DistinctFamilies==12);
  end
  report.InitializerContractsSeeds=20;
 case "smoke"
  D=jsondecode(fileread(fullfile(taskRoot,'Inputs','designs.json')));
  config=initialize_computation(fullfile(taskRoot,'Records'));
  [r,~,receipt]=run_candidate(D(1),'baseline',config);
  assert(receipt.Pass&&numel(r.screens.ExactRatio)==16&&all(r.screens.Observed|~r.screens.Applicable));
  report=struct('Pass',true,'Candidate',D(1).id,'NewCompleteFEModels',1,'Feasibility',r.conditionally_feasible);
 case "compute"
  D=jsondecode(fileread(fullfile(taskRoot,'Inputs','designs.json')));
  assert(numel(D)==192&&numel(unique(string({D.family})))==24);
  root=fullfile(taskRoot,'Records');config=initialize_computation(root);
  options=["baseline","central130","cover130","both130"];keys=["B00","B10","B01","B11"];
  rows=cell(numel(D),1);
  for k=1:numel(D)
   ix=find(keys==string(D(k).connection_package));assert(isscalar(ix));
   [r,s,receipt]=run_candidate(D(k),char(options(ix)),config);clear s
   rows{k}=struct('ID',D(k).id,'Pass',receipt.Pass,'Feasible',r.conditionally_feasible,'Mass_kg',r.mass_kg,'ReceiptSHA256',file_sha256(fullfile(root,D(k).id,'completion.json')));
   fprintf('CONFIRMATION %d/%d %s elapsed %.1f s\n',k,numel(D),D(k).id,toc(t));
  end
  report=struct('Pass',true,'Candidates',vertcat(rows{:}),'NewCompleteFEModels',192,'ImplementationSHA256',config.codeSHA);
 case "analyze"
  P=analysis_load_options(fullfile(packageRoot,'Data','Analysis','configuration.json'));
  P.FrozenProtocolSHA256=analysis_hash_file(protocol);
  [C,cat]=analysis_prepare_catalogue(fullfile(taskRoot,'Inputs','designs.json'),fullfile(taskRoot,'Records'),fullfile(taskRoot,'Catalogue'),P.PilotStageCost);
  [truth,costs,vault]=analysis_load_sealed_vault(C,fullfile(taskRoot,'Records'),P,fullfile(taskRoot,'Vault'));
  result=confirmation_run_benchmark(C,truth,costs,P,fullfile(taskRoot,'Benchmark'));
  report=struct('Pass',true,'Catalogue',cat,'Vault',vault,'Benchmark',result);
 otherwise
  error('Unknown action');
end
report.ProtocolSHA256=analysis_hash_file(protocol);report.Elapsed_s=toc(t);report.MATLAB=version;
analysis_write_json_new(fullfile(taskRoot,"report_"+string(action)+".json"),report);
end
