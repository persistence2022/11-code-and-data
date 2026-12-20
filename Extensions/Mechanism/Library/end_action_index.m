function index=end_action_index(T,caseIDs,ne)
                                                                              
assert(isscalar(ne)&&isfinite(ne)&&ne>=1&&ne==fix(ne),'Computation:ElementCount','Positive integer element count required');
caseIDs=string(caseIDs(:));assert(numel(unique(caseIDs))==numel(caseIDs));
[found,ix]=ismember(string(T.Case),caseIDs);assert(all(found),'Computation:EndCases','Unknown end-action case');
groups=accumarray(ix,(1:height(T))',[numel(caseIDs),1],@(x){x});
expectedElement=repelem((1:ne)',2,1);expectedEnd=repmat([1;2],ne,1);
for j=1:numel(groups)
 r=groups{j};r=r(:);assert(numel(r)==2*ne,'Computation:EndCount','Require every element end once per case');
 [~,ord]=sortrows([T.Element(r),T.End(r)],[1 2]);r=r(ord);r=r(:);
 assert(isequal(T.Element(r),expectedElement)&&isequal(T.End(r),expectedEnd),'Computation:EndMap','Invalid end-action mapping');groups{j}=r;
end
index=struct('CaseIDs',caseIDs,'Rows',{groups},'SourceRowCount',height(T),'ElementCount',ne);
end
