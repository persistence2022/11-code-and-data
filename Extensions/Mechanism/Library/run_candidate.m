function [record,state,receipt]=run_candidate(design,option,config)
                                                                          
                                                                 
[~,design.connection]=connection_catalog(config.baseCatalog,design.connection,option);
expected=input_identity(design,config);
folder=fullfile(config.runRoot,string(design.id));completion=fullfile(folder,'completion.json');state=[];
if isfile(completion)
 receipt=jsondecode(fileread(completion));assert(receipt.Pass&&strcmp(receipt.InputSHA256,expected)&&strcmp(receipt.PhysicsIdentitySHA256,config.codeSHA));
 current=output_inventory(folder);assert(isequaln(current(:),receipt.Files(:)),'Computation:OutputChanged','Recursive artifact inventory changed.');
 z=load(fullfile(folder,'trace.mat'),'trace');record=z.trace.record;
 assert(all(z.trace.completed)&&all(record.screens.Observed|~record.screens.Applicable));
 assert(strcmp(record.input_sha256,expected));receipt.ResumeDisposition='verified_complete_record';return;
end
assert(~isfolder(folder),'Computation:PartialCache','Incomplete output exists. Preserve it; explicitly choose a new attempt root.');
[record,state]=evaluate_candidate(design,option,config,0:3);
assert(all(state.completed)&&all(record.screens.Observed|~record.screens.Applicable));
rows=output_inventory(folder);
receipt=struct('SchemaVersion','completed-candidate','Pass',true,'CandidateID',design.id,'Option',option,...
 'InputSHA256',expected,'PhysicsIdentitySHA256',config.codeSHA,'Files',rows,'ScientificFeasibility',record.conditionally_feasible,...
 'FullStateRetained',config.retainFullState,'ResumeDisposition','fresh_complete_record',...
 'RunnerSHA256',file_sha256(mfilename('fullpath')+".m"),'NoPartialCacheReuse',true);
s=jsonencode(receipt,PrettyPrint=true);f=fopen(completion,'w','n','UTF-8');assert(f>0);c=onCleanup(@()fclose(f));fprintf(f,'%s',s);
end
function v=shaText(s)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(unicode2native(char(s),'UTF-8'));v=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
