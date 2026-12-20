function [identity,payload]=input_identity(design,config)
                                                                              
                                                                            
operational={'runRoot','retainFullState','exportNativeReference','stop_on_exact_failure'};
c=config;for j=1:numel(operational),if isfield(c,operational{j}),c=rmfield(c,operational{j});end,end
files=struct('Field',{},'SHA256',{});
paths={'parameters','upper','sourceManifest'};
for j=1:numel(paths)
 k=paths{j};if isfield(config,k),assert(isfile(config.(k)));files(end+1)=struct('Field',k,'SHA256',shaFile(config.(k)));end            
end
if isfield(config,'fatigue')&&isfield(config.fatigue,'source_path')
 assert(isfile(config.fatigue.source_path));files(end+1)=struct('Field','fatigue.source_path','SHA256',shaFile(config.fatigue.source_path));
end
here=fileparts(mfilename('fullpath'));code={'evaluate_candidate.m','run_candidate.m','full_stability_evaluate.m',...
 'full_stress_operator.m','end_action_index.m','input_identity.m'};
for j=1:numel(code),files(end+1)=struct('Field',['computation_code/' code{j}],'SHA256',shaFile(fullfile(here,code{j})));end            
                                                                          
assert(isfield(config,'sourceManifest')&&isfile(config.sourceManifest));
manifest=jsondecode(fileread(config.sourceManifest));sourceRoot=fileparts(config.sourceManifest);
dependencies=struct('RelativePath',{},'SHA256',{});
for j=1:numel(manifest.Files)
 row=manifest.Files(j);source=fullfile(sourceRoot,strrep(row.Path,'/',filesep));actual=shaFile(source);
 assert(strcmp(actual,row.SHA256),'Computation:DependencyChanged','Scientific dependency changed after initialization: %s',source);
 dependencies(end+1)=struct('RelativePath',row.Path,'SHA256',actual);            
end
c=canonical_paths(c,computation_root());
payload=struct('SchemaVersion','complete-current-input','Design',design,'ScientificConfig',c,'CurrentInputFiles',files,'VerifiedDependencies',dependencies);
identity=shaBytes(unicode2native(jsonencode(payload,ConvertInfAndNaN=false),'UTF-8'));
end
function h=shaFile(p)
f=fopen(p,'rb');assert(f>0);clean=onCleanup(@()fclose(f));md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(f),md.update(fread(f,1048576,'*uint8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
function h=shaBytes(b)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(b);h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end

function v=canonical_paths(v,root)
if isstruct(v),n=fieldnames(v);for i=1:numel(v),for k=1:numel(n),v(i).(n{k})=canonical_paths(v(i).(n{k}),root);end,end
elseif iscell(v),for i=1:numel(v),v{i}=canonical_paths(v{i},root);end
elseif ischar(v)||isstring(v),v=replace(string(v),string(root),"<COMPUTATION_ROOT>");v=replace(v,'\','/');if isscalar(v),v=char(v);end
end
end
