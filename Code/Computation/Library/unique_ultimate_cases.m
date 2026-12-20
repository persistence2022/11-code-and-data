function [uniqueIDs,ledger]=unique_ultimate_cases(model)
                                                                           
uniqueIDs=strings(0,1);keys=strings(0,1);rows={};
for j=1:numel(model.cases)
 c=model.cases(j);id=string(c.id);if ~(startsWith(id,'CUT_ULS_')||startsWith(id,'HUBSRC_')),continue;end
 groups=sort(string(c.gravity_groups));nodal=sortrows(c.nodal,1:7);distributed=sortrows(c.element_loads_global_N_m,1:4);
 q=struct('nodal',nodal,'gravity',c.gravity_m_s2,'groups',groups,'distributed',distributed);key=shaText(jsonencode(q));
 k=find(keys==key,1);if isempty(k),k=numel(keys)+1;keys(k)=key;uniqueIDs(k)=id;end
 rows{end+1}=table(id,uniqueIDs(k),key,j,'VariableNames',{'SourceCase','UniqueCase','RecipeSHA256','ModelCaseIndex'});            
end
ledger=vertcat(rows{:});assert(sum(startsWith(uniqueIDs,'CUT_ULS_'))==28,'Computation:CutIdentity','Existing exact cut recipe count changed');
assert(sum(contains(uniqueIDs,'_G110'))==30&&sum(contains(uniqueIDs,'_G135'))==30,'Computation:HubIdentity','Actual source hub exact recipe count changed');
end
function h=shaText(s)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(unicode2native(char(s),'UTF-8'));h=string(lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[])));
end
