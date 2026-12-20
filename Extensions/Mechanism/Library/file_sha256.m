function h=file_sha256(value,isFile)
if nargin<2,isFile=true;end
if isFile
 fid=fopen(value,'rb');assert(fid>0,'Computation:MissingFile','Cannot hash %s',value);c=onCleanup(@()fclose(fid));bytes=fread(fid,Inf,'*uint8');
else
 bytes=unicode2native(char(value),'UTF-8');
end
md=java.security.MessageDigest.getInstance('SHA-256');md.update(bytes);
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
