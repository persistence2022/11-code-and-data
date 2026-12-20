function [mu,sd,info]=gp_partial_gp(X,topology,Y,Q,qTopology,relative,P)
                                                              
                                                                       
                                                                             
if nargin<7||isempty(P),P=gp_options();end
if nargin<6||isempty(relative),relative=ones(1,size(X,2));end
X=double(X);Q=double(Q);Y=double(Y);topology=string(topology(:));qTopology=string(qTopology(:));
assert(size(X,1)==size(Y,1)&&size(X,1)==numel(topology));
assert(size(Q,2)==size(X,2)&&size(Q,1)==numel(qTopology));
assert(all(isfinite(X),'all')&&all(isfinite(Q),'all'));
assert(all(isnan(Y)|isfinite(Y)&Y>=0,'all'),'GP:Target','Targets must be finite nonnegative or NaN');
assert(numel(relative)==size(X,2)&&all(relative>0));
nq=size(Q,1);ny=size(Y,2);mu=repmat(P.PriorMu,nq,ny);sd=repmat(P.PriorSD,nq,ny);
observed=~isnan(Y);[masks,~,groups]=unique(observed','rows','stable');
info=struct('ObservedCounts',sum(observed,1),'UniqueMasks',size(masks,1),'Groups',[],'Transform','log1p(u)-log(2)');
ginfo=cell(size(masks,1),1);
for g=1:size(masks,1)
 rows=find(masks(g,:));cols=find(groups==g);n=numel(rows);
 gi=struct('Columns',cols(:)','TrainingRows',rows(:)','Count',n,'Jitter',NaN);
 if n==0,ginfo{g}=gi;continue;end
 target=log1p(Y(rows,cols))-log(2);
 if n==1
  mu(:,cols)=repmat(target,nq,1);sd(:,cols)=P.PriorSD;ginfo{g}=gi;continue;
 end
 center=mean(X(rows,:),1);scale=std(X(rows,:),0,1);scale(~isfinite(scale)|scale<1e-12)=1;
 Z=(X(rows,:)-center)./scale;Zq=(Q-center)./scale;
 ycenter=mean(target,1);yscale=max(std(target,0,1),P.MinimumOutputScale);yn=(target-ycenter)./yscale;
 ell=sqrt(max(size(X,2),1))*reshape(relative,1,[]);
 K=kernel(Z,topology(rows),Z,topology(rows),ell,P.CategoryLength);
 Ks=kernel(Zq,qTopology,Z,topology(rows),ell,P.CategoryLength);
 jitter=P.InitialJitter;L=[];
 for attempt=1:7
  [L,flag]=chol(K+(P.NoiseSD^2+jitter)*eye(n),'lower');if flag==0,break;end
  jitter=jitter*10;
 end
 assert(flag==0,'GP:Cholesky','GP covariance factorization failed');
 mu(:,cols)=(Ks*(L'\(L\yn))).*yscale+ycenter;
 v=L\Ks';vv=max(1-sum(v.^2,1)',P.LatentVarianceFloor);
 sd(:,cols)=sqrt(vv).*yscale;
 gi.Jitter=jitter;gi.InputCenter=center;gi.InputScale=scale;gi.OutputCenter=ycenter;gi.OutputScale=yscale;ginfo{g}=gi;
end
info.Groups=ginfo;
assert(all(isfinite(mu),'all')&&all(isfinite(sd)&sd>0,'all'));
end

function K=kernel(A,aCat,B,bCat,ell,catLength)
As=A./ell;Bs=B./ell;D=max(sum(As.^2,2)+sum(Bs.^2,2)'-2*(As*Bs'),0);r=sqrt(D);t=sqrt(5)*r;
K=(1+t+(5/3)*D).*exp(-t).*exp(-double(aCat~=bCat')/catLength);
end
