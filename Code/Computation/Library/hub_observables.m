function out=hub_observables(model,result)
ids=string({model.cases.id});ix=find(startsWith(ids,'HUBSRC_'));hub=model.key_nodes.hub;cut=model.key_nodes.cut;
offset=model.nodes(hub,:)-model.nodes(cut,:);total=zeros(numel(ix),1);relative=total;upperStress=total;
for j=1:numel(ix)
 u=result.FullU(:,ix(j));uh=u(6*hub-5:6*hub-3)';uc=u(6*cut-5:6*cut-3)';theta=u(6*cut-2:6*cut)';ur=uh-uc-cross(theta,offset);
 total(j)=hypot(uh(1),uh(2));relative(j)=hypot(ur(1),ur(2));
 q=result.EndActions(result.EndActions.Case==ids(ix(j))&result.EndActions.Group=="tube",:);upperStress(j)=max(q.NominalSigma_Pa);
end
[a,ai]=max(total);[b,bi]=max(relative);[c,ci]=max(upperStress);
out=struct('MaxAbsoluteHorizontal_m',a,'AbsoluteControlCase',ids(ix(ai)),'MaxRelativeHorizontal_m',b,'RelativeControlCase',ids(ix(bi)),...
 'MaxUpperEndNominalStress_Pa',c,'UpperStressControlCase',ids(ix(ci)),...
 'Scope','Extreme hub ULS diagnostic. Not an operational SLS acceptance or source-synchronous full-height reconstruction.');
end
