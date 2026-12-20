function report=run_mechanism_extension(newOutputDirectory,archiveRoot,mode)
                                                                                
here=fileparts(mfilename('fullpath'));addpath(here);addpath(fullfile(here,'Library'),'-begin');
if nargin<2||isempty(archiveRoot),archiveRoot=fileparts(fileparts(here));end
if nargin<3||isempty(mode),mode='prepare';end
assert(any(strcmp(string(mode),["prepare","formal"])), 'Mode must be prepare or formal');
output=char(newOutputDirectory);archiveRoot=char(archiveRoot);
assert(~isfolder(output)&&~isfile(output),'Refuse existing output directory');
binding=jsondecode(fileread(fullfile(here,'source_binding.json')));
for j=1:numel(binding.Files)
 assert(strcmp(file_sha256(fullfile(here,binding.Files(j).Path)),binding.Files(j).SHA256),'Source changed');
end
originalPath=fullfile(here,'request.json');assert(strcmp(file_sha256(originalPath),binding.RequestSHA256));
original=jsondecode(fileread(originalPath));request=original;request.ArchiveRoot=archiveRoot;
assert(isequaln(rmfield(request,'ArchiveRoot'),rmfield(original,'ArchiveRoot')));
entries=request.Entries;if iscell(entries),entries=[entries{:}];end
for i=1:numel(entries)
 candidates=entries(i).Candidates;if iscell(candidates),candidates=[candidates{:}];end
 for j=1:numel(candidates)
  files=candidates(j).Files;if iscell(files),files=[files{:}];end
  for k=1:numel(files),assert(strcmp(file_sha256(fullfile(archiveRoot,files(k).Path)),files(k).SHA256),'Input changed');end
 end
end
retained=jsondecode(fileread(fullfile(here,'retained_reference_binding.json')));
for j=1:numel(retained.Files),assert(strcmp(file_sha256(fullfile(archiveRoot,retained.Files(j).Path)),retained.Files(j).SHA256),'Reference changed');end
mkdir(output);requestPath=fullfile(output,'request.json');writeJSON(requestPath,request);
roundtrip=jsondecode(fileread(requestPath));assert(isequaln(rmfield(roundtrip,'ArchiveRoot'),rmfield(original,'ArchiveRoot')));
report=struct('Pass',true,'Executed',false,'OnlyChangedField','ArchiveRoot',...
 'OriginalRequestSHA256',file_sha256(originalPath),'RequestPath',requestPath,...
 'RequestSHA256',file_sha256(requestPath),'RuntimeBindingSHA256',file_sha256(fullfile(here,'source_binding.json')));
writeJSON(fullfile(output,'preparation_report.json'),report);
if strcmp(mode,'formal')
 report=run_extension(requestPath,fullfile(output,'results'));
end
end
function writeJSON(path,value)
fid=fopen(path,'w','n','UTF-8');assert(fid>0);cleaner=onCleanup(@()fclose(fid));
fprintf(fid,'%s',jsonencode(value,'PrettyPrint',true));
end
