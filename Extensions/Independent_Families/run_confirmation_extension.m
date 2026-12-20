function result=run_confirmation_extension(mode,newOutputDirectory,packageRoot)
                                                                              
here=fileparts(mfilename('fullpath'));
if nargin<3,packageRoot=fileparts(fileparts(here));end
source=fullfile(here,'Frozen_Source');mode=string(mode);
assert(ismember(mode,["prepare","smoke","formal","replay"]),'Confirmation:Mode','Choose prepare, smoke, formal or replay.');
out=char(java.io.File(char(newOutputDirectory)).getCanonicalPath());
src=char(java.io.File(here).getCanonicalPath());
assert(~isfolder(out)&&~isfile(out),'Confirmation:Overwrite','Use a new output directory.');
assert(~startsWith(lower(strrep([out filesep],'\','/')),lower(strrep([src filesep],'\','/'))),'Confirmation:Location','Output must be outside this module.');
assert(isfolder(fileparts(out)),'Confirmation:Parent','Create the output parent first.');
manifest=jsondecode(fileread(fullfile(here,'Frozen_Source_Manifest.json')));
for k=1:numel(manifest.Files)
 f=manifest.Files(k);assert(strcmpi(fileSHA(fullfile(source,f.Path)),f.SHA256),'Confirmation:Identity','Frozen source changed.');
end
mkdir(out);
for k=1:numel(manifest.Files)
 f=manifest.Files(k);[ok,msg]=copyfile(fullfile(source,f.Path),fullfile(out,f.Path));assert(ok,'Confirmation:Copy','%s',msg);
 assert(strcmpi(fileSHA(fullfile(out,f.Path)),f.SHA256));
end
savedPath=path;restorePath=onCleanup(@()path(savedPath));            
addpath(fullfile(packageRoot,'Code','Analysis','Core'),'-begin');
addpath(fullfile(packageRoot,'Code','Analysis','GP'),'-begin');
addpath(out,'-begin');
clear run_confirmation confirmation_generate_inputs confirmation_initial_ids confirmation_run_benchmark confirmation_run_search;
rehash;
result=struct('Pass',true,'Mode',char(mode),'NewOutputDirectory',out,'FrozenSourceManifestSHA256',fileSHA(fullfile(here,'Frozen_Source_Manifest.json')),'NewFESolves',0);
if mode=="prepare",writeNew(fullfile(out,'construction_report.json'),result);return;end
if mode=="replay"
 for item=["Inputs","Records"]
  original=fullfile(here,'Data',char(item));assert(isfolder(original),'Confirmation:Data','Complete supplied task data required.');
  [ok,msg]=copyfile(original,fullfile(out,char(item)));assert(ok,'Confirmation:Copy','%s',msg);
 end
 verifyData(here,out);
 result.Analysis=run_confirmation('analyze',packageRoot,out);
else
 result.Generation=run_confirmation('generate',packageRoot,out);
 result.Smoke=run_confirmation('smoke',packageRoot,out);result.NewFESolves=1;
 if mode=="formal"
  result.Computation=run_confirmation('compute',packageRoot,out);
  result.Analysis=run_confirmation('analyze',packageRoot,out);
  result.NewFESolves=192;
 end
end
writeNew(fullfile(out,'construction_report.json'),result);
end
function verifyData(here,out)
D=jsondecode(fileread(fullfile(here,'Data_Manifest.json')));
for k=1:numel(D.Files)
 f=D.Files(k);assert(strcmpi(fileSHA(fullfile(out,f.Path)),f.SHA256),'Confirmation:DataIdentity','Copied task data changed.');
end
end
function value=fileSHA(filename)
fid=fopen(filename,'rb');assert(fid>=0,'Confirmation:Missing','Missing %s',filename);c=onCleanup(@()fclose(fid));            
bytes=fread(fid,Inf,'*uint8');digest=java.security.MessageDigest.getInstance('SHA-256');if ~isempty(bytes),digest.update(bytes);end
value=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2).',1,[]));
end
function writeNew(filename,value)
assert(~isfile(filename));fid=fopen(filename,'w','n','UTF-8');assert(fid>=0);c=onCleanup(@()fclose(fid));            
fwrite(fid,jsonencode(value,'PrettyPrint',true),'char');
end
