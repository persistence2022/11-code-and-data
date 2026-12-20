function result=run_cost_reference(mode,newOutputDirectory)
                                                                           
                                                                       
root=fileparts(mfilename('fullpath'));mode=string(mode);
assert(isscalar(mode)&&ismember(mode,["smoke","formal"]),'CostReference:Mode','Choose smoke or formal.');
source=char(java.io.File(root).getCanonicalPath());
target=char(java.io.File(char(newOutputDirectory)).getCanonicalPath());
assert(~isfolder(target)&&~isfile(target),'CostReference:Exists','Use a new output directory.');
sourceKey=lower(strrep(source,'\','/'));targetKey=lower(strrep(target,'\','/'));
assert(~startsWith([targetKey '/'],[sourceKey '/'])&&~startsWith([sourceKey '/'],[targetKey '/']),'CostReference:Location','Output must be separate from the delivered module.');
assert(isfolder(fileparts(target)),'CostReference:Parent','The output parent must exist.');
inventoryPath=fullfile(root,'Packaging','runtime_inventory.json');inventory=jsondecode(fileread(inventoryPath));
entries=inventory.RuntimeBaseFiles;assert(numel(entries)==inventory.RuntimeBaseFileCount&&numel(entries)>0);
paths=string({entries.Path});hashes=string({entries.SHA256});
if mode=="formal"
 paths(end+1)=string(inventory.FormalAdditionalGateFile.Path);hashes(end+1)=string(inventory.FormalAdditionalGateFile.SHA256);
 content=jsondecode(fileread(fullfile(root,'Content_Manifest.json')));entry=content.Files(strcmp({content.Files.Path},'Audit/audit_comparator.py'));assert(numel(entry)==1);
 paths(end+1)=string(entry.Path);hashes(end+1)=string(entry.SHA256);
 gate=jsondecode(fileread(fullfile(root,'Results','smoke','run_report.json')));
 assert(gate.Pass&&gate.ReferenceIdentityPass&&strcmpi(gate.SourceBindingSHA256,fileSHA(fullfile(root,'Protocol','source_binding.json'))),'CostReference:Smoke','Accepted smoke gate mismatch.');
end
assert(numel(unique(paths))==numel(paths));
for k=1:numel(paths)
 p=char(paths(k));assert(isempty(regexp(p,'(^/|^[A-Za-z]:|\\|(^|/)\.\.(/|$))','once')),'CostReference:Relative','Invalid relative path.');
 assert(strcmpi(fileSHA(fullfile(root,p)),hashes(k)),'CostReference:Identity','Changed input %s',p);
end
mkdir(target);copied=repmat(struct('Path','','SHA256',''),numel(paths),1);
for k=1:numel(paths)
 dest=fullfile(target,char(paths(k)));parent=fileparts(dest);if ~isfolder(parent),mkdir(parent);end
 [ok,msg]=copyfile(fullfile(root,char(paths(k))),dest);assert(ok,'CostReference:Copy','%s',msg);
 actual=fileSHA(dest);assert(strcmpi(actual,hashes(k)),'CostReference:CopiedIdentity','Copied byte mismatch.');
 copied(k)=struct('Path',char(paths(k)),'SHA256',actual);
end
construction=struct('Pass',true,'Mode',char(mode),'ConstructionOnly',true,'SourceModule',root,'WorkingDirectory',target,'Files',copied,'RuntimeInventorySHA256',fileSHA(inventoryPath),'ConstructorSHA256',fileSHA([mfilename('fullpath') '.m']));
writeNew(fullfile(target,'construction_report.json'),construction);
oldPath=path;restorePath=onCleanup(@()path(oldPath));            
addpath(fullfile(target,'Comparator'),'-begin');addpath(fullfile(target,'Code','Analysis','Core'),'-begin');addpath(fullfile(target,'Code','Analysis','GP'),'-begin');
names=["run_comparator","dpof_acquisition_scores","dpof_run_search","test_dpof_contracts","analysis_bootstrap"];
for k=1:numel(names),clear(char(names(k)));end
rehash;
resolved=which('run_comparator');assert(strcmpi(strrep(resolved,'\','/'),strrep(fullfile(target,'Comparator','run_comparator.m'),'\','/')),'CostReference:Resolution','Comparator must resolve from the new working copy.');
result=run_comparator(mode);
end
function value=fileSHA(filename)
fid=fopen(filename,'rb');assert(fid>=0,'CostReference:Missing','Cannot open %s',filename);cleanup=onCleanup(@()fclose(fid));            
bytes=fread(fid,Inf,'*uint8');digest=java.security.MessageDigest.getInstance('SHA-256');if ~isempty(bytes),digest.update(bytes);end
value=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2).',1,[]));
end
function writeNew(filename,value)
assert(~isfile(filename));fid=fopen(filename,'w','n','UTF-8');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));            
fwrite(fid,jsonencode(value,'PrettyPrint',true),'char');
end
