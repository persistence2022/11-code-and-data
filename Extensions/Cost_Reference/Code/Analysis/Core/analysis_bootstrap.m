function identity=analysis_bootstrap()
                                                                              
code=fileparts(fileparts(mfilename('fullpath')));root=fileparts(fileparts(code));
addpath(fullfile(code,'Core'),'-begin');addpath(fullfile(code,'GP'),'-begin');
p=fullfile(root,'Verification','Analysis','code_manifest.json');M=analysis_read_json(p);
entries=repmat(struct('Function','','Path','','SHA256',''),numel(M.Code),1);
for k=1:numel(M.Code)
 f=M.Code(k);target=fullfile(root,f.Path);assert(strcmpi(analysis_hash_file(target),f.SHA256),'Analysis:Identity','Changed source: %s',f.Path);
 [~,name,ext]=fileparts(target);resolved='';
 if strcmp(ext,'.m')&&ismember(string(fileparts(target)),[string(fullfile(code,'Core')),string(fullfile(code,'GP'))])
  resolved=which(name);assert(strcmpi(strrep(resolved,'\','/'),strrep(target,'\','/')),'Analysis:Resolution','Wrong source resolved for %s',name);
 end
 entries(k)=struct('Function',name,'Path',resolved,'SHA256',f.SHA256);
end
identity=struct('PackageRoot',root,'Resolved',entries,'CodeManifestSHA256',analysis_hash_file(p));
end
