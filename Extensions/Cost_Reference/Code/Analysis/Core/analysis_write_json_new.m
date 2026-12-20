function analysis_write_json_new(path,value)
                                                                 
assert(~isfile(path),'Analysis:Overwrite','Refusing to replace %s',path);
fid=fopen(path,'w','n','UTF-8');assert(fid>=0);c=onCleanup(@()fclose(fid));
fprintf(fid,'%s\n',jsonencode(value,PrettyPrint=true));
end
