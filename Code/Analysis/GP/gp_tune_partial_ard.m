function [relative,info]=gp_tune_partial_ard(X,topology,Y,family,P)
                                                                              
if nargin<5,P=gp_options();end
family=string(family(:));topology=string(topology(:));families=unique(family);p=size(X,2);relative=ones(1,p);
info=struct('Families',numel(families),'Trials',0,'Loss',NaN,'ValidationCells',0,'ValidationScreens',0,'GroupFolds',[]);
if numel(families)<P.MinimumTuningFamilies,return;end
stream=RandStream('mt19937ar','Seed',P.FoldSeed);ord=randperm(stream,numel(families));
foldByFamily=zeros(numel(families),1);foldByFamily(ord)=1+mod((0:numel(families)-1)',P.Folds);
[~,fi]=ismember(family,families);fold=foldByFamily(fi);info.GroupFolds=table(families,foldByFamily);
[best,ncells,nscreens]=objective(relative);info.Trials=1;
for rho=P.GlobalMultipliers
 trial=repmat(rho,1,p);[loss,~,~]=objective(trial);info.Trials=info.Trials+1;
 if loss<best-1e-12,best=loss;relative=trial;end
end
for j=1:p
 start=relative;
 for factor=P.CoordinateMultipliers
  trial=start;trial(j)=min(max(start(j)*factor,P.RelativeBounds(1)),P.RelativeBounds(2));
  if isequal(trial,relative),continue;end
  [loss,~,~]=objective(trial);info.Trials=info.Trials+1;
  if loss<best-1e-12,best=loss;relative=trial;end
 end
end
info.Loss=best;info.ValidationCells=ncells;info.ValidationScreens=nscreens;

function [loss,ncells,nscreens]=objective(rel)
 errors=nan(size(Y));
 for k=1:P.Folds
  tr=fold~=k;va=fold==k;if ~any(va),continue;end
  [pred,~]=gp_partial_gp(X(tr,:),topology(tr),Y(tr,:),X(va,:),topology(va),rel,P);
  target=log1p(Y(va,:))-log(2);err=abs(pred-target);
  eligible=sum(isfinite(Y(tr,:)),1)>=2;err(:,~eligible)=NaN;errors(va,:)=err;
 end
 byScreen=mean(errors,1,'omitnan');valid=isfinite(byScreen);ncells=sum(isfinite(errors),'all');nscreens=sum(valid);
 if any(valid),loss=mean(byScreen(valid))+P.Regularization*mean(log(rel).^2);else,loss=Inf;end
end
end
