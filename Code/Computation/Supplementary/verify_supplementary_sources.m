function manifest=verify_supplementary_sources()
                                                                          
here=fileparts(mfilename('fullpath'));root=fileparts(fileparts(fileparts(here)));
manifest=jsondecode(fileread(fullfile(here,'source_manifest.json')));
for j=1:numel(manifest.Files)
 a=manifest.Files(j);p=fullfile(root,strrep(a.Path,'/',filesep));
 assert(isfile(p)&&strcmp(fileSHA(p),a.SHA256),'Supplement:Identity','Changed or missing packaged file: %s',a.Path);
end
end
function h=fileSHA(p)
f=fopen(p,'rb');assert(f>0);c=onCleanup(@()fclose(f));md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(f),md.update(fread(f,1048576,'*uint8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
