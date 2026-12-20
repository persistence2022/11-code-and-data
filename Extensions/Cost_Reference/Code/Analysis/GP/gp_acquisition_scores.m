function [score,detail]=gp_acquisition_scores(mu,sd,applicable,observed,ratio,screenStage,mass,bestMass,stageCost,kind,costAware)
                                                                                 
                                                                     
                                                          
assert(isequal(size(mu),size(sd),size(applicable),size(observed),size(ratio)));
[n,j]=size(mu);screenStage=reshape(screenStage,1,[]);mass=mass(:);
assert(numel(screenStage)==j&&size(stageCost,1)==n&&size(stageCost,2)==3);
assert(all(isfinite(stageCost)&stageCost>0,'all')&&all(isfinite(mass)&mass>0));
assert(all(isfinite(mu),'all')&&all(isfinite(sd)&sd>0,'all'));
applicable=logical(applicable);observed=logical(observed)&applicable;
assert(all(isfinite(ratio(observed))&ratio(observed)>=0));
knownFail=any(observed&ratio>1+1e-10,2);
unknown=applicable&~observed;
p=0.5*erfc(mu./sd/sqrt(2));p=max(min(p,1-1e-12),1e-12);
p(~applicable|observed&ratio<=1+1e-10)=1;p(observed&ratio>1+1e-10)=0;
lp=log(max(p,realmin));logQ=sum(lp,2);
expectedCost=zeros(n,1);
for s=1:3
 before=applicable&screenStage<s;survival=exp(sum(lp.*before,2));
 expectedCost=expectedCost+stageCost(:,s).*survival;
end
expectedCost=max(expectedCost,1e-9);
switch string(kind)
 case "exploitation"
  score=logQ;
  if isfinite(bestMass)
   improvement=max(bestMass-mass,0)/bestMass;
   if any(improvement>0&~knownFail),score=log(max(improvement,realmin))+logQ;end
  end
 case {"boundary_standard","boundary_control"}
  z=mu./sd;value=log(sd)-0.5*z.^2-0.5*log(2*pi);value(~unknown)=-Inf;
  if string(kind)=="boundary_control",value=value+logQ-lp;end
  score=max(value,[],2);
 otherwise,error('GP:Acquisition','Unknown acquisition kind');
end
if costAware,score=score-log(expectedCost);end
score(knownFail)=-Inf;
detail=struct('MarginalPass',p,'LogJointRanking',logQ,'ExpectedIncrementalCost_s',expectedCost,...
 'KnownInfeasible',knownFail,'UnknownApplicableCounts',sum(unknown,2),'Kind',string(kind),'CostAware',logical(costAware));
end
