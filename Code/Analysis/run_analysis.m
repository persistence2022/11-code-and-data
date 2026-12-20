function report=run_analysis(action,newOutputDirectory)
                                                                               
                                                                            
code=fileparts(mfilename('fullpath'));root=fileparts(fileparts(code));
addpath(fullfile(code,'Core'),'-begin');addpath(fullfile(code,'GP'),'-begin');addpath(fullfile(code,'Tests'),'-begin');
action=string(action);assert(ismember(action,["smoke","benchmark","transfer","common_prefix","contracts","inputs","prepare"]));
assert(~isfolder(newOutputDirectory)&&~isfile(newOutputDirectory),'Analysis:Overwrite','Output must be new');
identity=analysis_bootstrap();maxNumCompThreads(2);timer=tic;
manifest=analysis_read_json(fullfile(root,'Verification','Analysis','data_manifest.json'));
for k=1:numel(manifest.Files),f=manifest.Files(k);assert(strcmpi(analysis_hash_file(fullfile(root,f.Path)),f.SHA256),'Analysis:DataIdentity','Changed data: %s',f.Path);end
P=analysis_load_options(fullfile(root,'Data','Analysis','configuration.json'));
prepared=fullfile(root,'Data','Analysis','Prepared');
needsSavedCatalogue=ismember(action,["smoke","benchmark","transfer"]);
needsSavedPlan=action=="transfer";
if needsSavedCatalogue
 a=load(fullfile(prepared,'catalogue','catalogue.mat'),'C');C=a.C;
 a=load(fullfile(prepared,'vault','sealed_vault.mat'),'truth','stageCosts');truth=a.truth;costs=a.stageCosts;
 analysis_validate_catalogue(C);
end
if needsSavedPlan
 plan=readtable(fullfile(prepared,'transfer_plan.csv'),'TextType','string');
end
                                                                            
                                                                         
access=struct('WrapperCatalogueLoaded',needsSavedCatalogue,...
 'WrapperResponseVaultLoaded',needsSavedCatalogue,'WrapperTransferPlanLoaded',needsSavedPlan,...
 'CommonPrefixOwnsSavedReads',action=="common_prefix",...
 'IntegrityVerification','All registered data bytes are hashed; no response values are deserialized by this verification');
mkdir(newOutputDirectory);detail=struct();
switch action
 case "inputs"
  detail=analysis_generate_inputs(fullfile(root,'Data','Analysis','generator_configuration.json'),fullfile(newOutputDirectory,'inputs'));
 case "prepare"
  records=fullfile(root,'Data','Computational','Records');
  [freshC,detail.Catalogue]=analysis_prepare_catalogue(fullfile(root,'Data','Analysis','designs.json'),records,fullfile(newOutputDirectory,'catalogue'),P.PilotStageCost);
  [~,~,detail.Vault]=analysis_load_sealed_vault(freshC,records,P,fullfile(newOutputDirectory,'vault'));
  freshPlan=analysis_transfer_plan(freshC,P.TransferPlanSeed);writetable(freshPlan,fullfile(newOutputDirectory,'transfer_plan.csv'));
  detail.TransferPlanRows=height(freshPlan);
 case "benchmark"
  detail=analysis_run_benchmark(C,truth,costs,P,fullfile(newOutputDirectory,'search'));
 case "transfer"
  detail=analysis_run_transfer(C,truth,costs,plan,P,fullfile(newOutputDirectory,'transfer'));
 case "common_prefix"
  detail=analysis_common_prefix(root,fullfile(newOutputDirectory,'common_prefix'));
 case "contracts"
  detail.General=test_analysis_contracts(fullfile(newOutputDirectory,'general'));
  detail.Reporting=test_analysis_reporting_contracts(fullfile(newOutputDirectory,'reporting'));
  detail.Catalogue=test_analysis_catalogue_contracts(fullfile(newOutputDirectory,'catalogue'));
 case "smoke"
  detail=analysis_portable_smoke(root,C,truth,costs,P,fullfile(newOutputDirectory,'smoke'));
end
after=analysis_bootstrap();assert(strcmp(identity.CodeManifestSHA256,after.CodeManifestSHA256));
report=struct('Pass',true,'Action',action,'Scope','Portable same-machine analytical replay; reference evidence is retained separately',...
 'DependencyIdentity',identity,'DataManifestSHA256',analysis_hash_file(fullfile(root,'Verification','Analysis','data_manifest.json')),...
 'MATLABVersion',version,'MATLABRelease',version('-release'),'MaximumThreads',2,'NewFESolves',0,...
 'Elapsed_s',toc(timer),'DependencyAccess',access,'Detail',detail);
analysis_write_json_new(fullfile(newOutputDirectory,'run_report.json'),report);
end
