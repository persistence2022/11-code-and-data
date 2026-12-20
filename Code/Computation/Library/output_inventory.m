function rows=output_inventory(folder)
                                                                               
folder=char(java.io.File(folder).getCanonicalPath());files=dir(fullfile(folder,'**','*'));
rows=struct('RelativePath',{},'SHA256',{},'Bytes',{});
for j=1:numel(files)
 if files(j).isdir,continue;end
 p=fullfile(files(j).folder,files(j).name);relative=replace(extractAfter(string(p),strlength(string(folder))+1),'\','/');
 if relative=="completion.json",continue;end
 rows(end+1)=struct('RelativePath',char(relative),'SHA256',file_sha256(p),'Bytes',files(j).bytes);            
end
if ~isempty(rows),[~,ix]=sort(string({rows.RelativePath}));rows=rows(ix);end
end
