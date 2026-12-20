function [truth,stageCosts,report]=analysis_load_sealed_vault(C,recordRoots,P,newOutputDirectory)
                                                                        
assert(isfield(P,'FormalExecutionApproved')&&P.FormalExecutionApproved,'Analysis:Freeze','Formal response loading not released');
assert(isfield(P,'FrozenProtocolSHA256')&&strlength(string(P.FrozenProtocolSHA256))==64);
assert(~isfolder(newOutputDirectory),'Analysis:Overwrite','New vault output required');analysis_validate_catalogue(C);
roots=reshape(string(recordRoots),1,[]);n=numel(C.ID);truth=nan(size(C.Applicable));stageCosts=zeros(n,4);
receiptSHA=strings(n,1);traceSHA=receiptSHA;paths=receiptSHA;callElapsed=zeros(n,1);wall=tic;
for i=1:n
 candidates=fullfile(roots,C.ID(i),'completion.json');found=candidates(isfile(candidates));
 assert(isscalar(found),'Analysis:CompleteRecord','Exactly one complete record is required for %s',C.ID(i));
 receipt=analysis_read_json(found);folder=fileparts(found);assert(receipt.Pass&&string(receipt.CandidateID)==C.ID(i));
 assert(string(receipt.PhysicsIdentitySHA256)==C.PhysicsIdentitySHA256&&string(receipt.InputSHA256)==C.CandidateInputSHA256(i));
 required=["trace.mat","stage0_inputs.mat"];files=string({receipt.Files.RelativePath});
 for name=required
  ix=find(files==name);assert(isscalar(ix),'Analysis:Receipt','Missing/ambiguous artifact in completion manifest');
  assert(strcmpi(analysis_hash_file(fullfile(folder,name)),receipt.Files(ix).SHA256),'Analysis:ArtifactIdentity','Completed artifact changed');
 end
 assert(strcmpi(analysis_hash_file(fullfile(folder,'stage0_inputs.mat')),C.Stage0ArtifactSHA256(i)));
 loaded=load(fullfile(folder,'trace.mat'),'trace');trace=loaded.trace;r=trace.record;S=r.screens;
 assert(all(trace.completed)&&isequal(sort(reshape(r.completed_stages,1,[])),0:3));
 assert(string(r.id)==C.ID(i)&&string(r.input_sha256)==C.CandidateInputSHA256(i)&&string(r.code_sha256)==C.PhysicsIdentitySHA256);
 assert(isequal(string(S.Name),C.ScreenNames)&&isequal(reshape(S.SourceStage,1,[]),C.ScreenStage));
 assert(isequal(reshape(S.Applicable,1,[]),C.Applicable(i,:))&&all(S.Observed|~S.Applicable));
 assert(all(isfinite(S.ExactRatio(S.Applicable))&S.ExactRatio(S.Applicable)>=0));
 ratio=reshape(S.ExactRatio,1,[]);known=isfinite(C.BaseRatio(i,:));assert(isequal(ratio(known),C.BaseRatio(i,known)));
 ratio(~C.Applicable(i,:))=NaN;truth(i,:)=ratio;stageCosts(i,:)=reshape(r.stage_cost_s,1,[]);
 assert(all(isfinite(stageCosts(i,:))&stageCosts(i,:)>=0)&&all(stageCosts(i,2:4)>0));
 assert(r.mass_kg==C.Mass(i));receiptSHA(i)=analysis_hash_file(found);traceSHA(i)=analysis_hash_file(fullfile(folder,'trace.mat'));
 paths(i)=folder;callElapsed(i)=r.call_elapsed_s;
end
mkdir(newOutputDirectory);save(fullfile(newOutputDirectory,'sealed_vault.mat'),'truth','stageCosts','-v7');
T=table(C.ID,C.Family,C.Topology,C.ConnectionPackage,C.DiscoveryMask,C.TestMask,paths,receiptSHA,traceSHA,callElapsed,...
 'VariableNames',{'ID','Family','Topology','Package','Search','FixedTest','CandidateDirectory','CompletionSHA256','TraceSHA256','StoredCandidateCallElapsed_s'});
writetable([T,array2table(stageCosts,'VariableNames',{'StoredStage0_s','StoredStage1_s','StoredStage2_s','StoredStage3_s'})],...
 fullfile(newOutputDirectory,'vault_provenance.csv'));
report=struct('Pass',true,'Candidates',n,'ApplicableObservedCells',sum(C.Applicable,'all'),...
 'PhysicsIdentitySHA256',C.PhysicsIdentitySHA256,'FrozenProtocolSHA256',P.FrozenProtocolSHA256,...
 'StoredCandidateCallElapsedSum_s',sum(callElapsed),'StoredStageComputeSum_s',sum(stageCosts,'all'),...
 'VaultLoadWall_s',toc(wall),'VaultSHA256',analysis_hash_file(fullfile(newOutputDirectory,'sealed_vault.mat')),...
 'Scope','Full labels and new-formal stored costs are isolated in the evaluation vault. Candidate call elapsed excludes the outer process lifecycle; it is distinct from summed stage compute and replay lookup elapsed.');
analysis_write_json_new(fullfile(newOutputDirectory,'vault_report.json'),report);
end
