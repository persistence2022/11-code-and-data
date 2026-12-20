function [H,rigid,coeff]=full_stress_operator(model,result,cache,id,orderedEndActions)
                                                                             
c=find(string({model.cases.id})==string(id));assert(isscalar(c));u=result.FullU(:,c);
if nargin<5
 a=sortrows(result.EndActions(result.EndActions.Case==string(id),:),{'Element','End'});
else
 a=orderedEndActions;assert(all(string(a.Case)==string(id)));
end
assert(height(a)==2*cache.ne&&isequal(a.Element,repelem((1:cache.ne)',2,1))&&isequal(a.End,repmat([1;2],cache.ne,1)));
L=cache.Lengths;pi=a(1:2:end,:);pj=a(2:2:end,:);
N0=-pi.Fx_N;N1=pj.Fx_N-N0;My0=-pi.My_Nm;My1=-pi.Fz_N.*L;My2=pj.My_Nm-My0-My1;
Mz0=-pi.Mz_Nm;Mz1=pi.Fy_N.*L;Mz2=pj.Mz_Nm-Mz0-Mz1;torque=-pi.Mx_Nm;
coeff=[N0,N1,My0,My1,My2,Mz0,Mz1,Mz2,torque];values=zeros(numel(cache.GI),1);
for j=1:9,values=values+cache.FullGeometricCoefficients(:,j).*coeff(cache.GElement,j);end
G=sparse(cache.GI,cache.GJ,values,cache.nd,cache.nd);g=cache.T'*G*cache.T;
rigid=sparse(size(cache.p,2),size(cache.p,2));r=cache.k*u-cache.f(:,c);
for node=1:cache.nn
 master=cache.roots(node);if master==node,continue;end
 d=(cache.xyz(node,:)-cache.xyz(master,:))';force=r(6*node-5:6*node-3);
 h=(force*d'+d*force')/2-dot(force,d)*eye(3);ix=6*cache.rootID(master)-2:6*cache.rootID(master);rigid(ix,ix)=rigid(ix,ix)+h;
end
rigid=rigid(cache.free,cache.free);H=-((g+g')/2+rigid);
end
