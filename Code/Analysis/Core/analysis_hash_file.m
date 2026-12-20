function value=analysis_hash_file(path)
                                                     
fid=fopen(path,'rb');assert(fid>=0,'Analysis:Hash','Cannot open %s',path);
cleanup=onCleanup(@()fclose(fid));md=java.security.MessageDigest.getInstance('SHA-256');
while true
 bytes=fread(fid,1048576,'*uint8');if isempty(bytes),break;end
 md.update(bytes);
end
value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
