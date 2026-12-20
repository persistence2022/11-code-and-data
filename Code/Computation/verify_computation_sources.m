function manifest=verify_computation_sources()
here=fileparts(mfilename('fullpath'));addpath(fullfile(here,'Library'),'-begin');
manifest=jsondecode(fileread(fullfile(here,'source_manifest.json')));
for j=1:numel(manifest.Files)
 p=fullfile(here,strrep(manifest.Files(j).Path,'/',filesep));
 assert(isfile(p)&&strcmp(file_sha256(p),manifest.Files(j).SHA256),...
  'Computation:SourceChanged','Packaged source/input changed: %s',p);
end
assert(manifest.Prepared&&numel(manifest.Files)>40);
end
