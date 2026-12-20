function value=analysis_read_json(path)
                                                                      
fid=fopen(path,'rb');assert(fid>=0,'Analysis:JSON','Cannot open %s',path);
c=onCleanup(@()fclose(fid));bytes=fread(fid,Inf,'*uint8')';
if numel(bytes)>=3&&isequal(bytes(1:3),uint8([239 187 191])),bytes=bytes(4:end);end
value=jsondecode(native2unicode(bytes,'UTF-8'));
end
