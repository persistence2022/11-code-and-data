function write_json(path,value)
payload=jsonencode(value,PrettyPrint=true);assert(~isfile(path));f=fopen(path,'w','n','UTF-8');assert(f>0);clean=onCleanup(@()fclose(f));fprintf(f,'%s',payload);
end
