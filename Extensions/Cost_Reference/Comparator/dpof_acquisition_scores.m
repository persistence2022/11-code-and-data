function [score,detail]=dpof_acquisition_scores(mu,sd,applicable,observed,ratio,screenStage,mass,bestMass,stageCost,kind,costAware)
                                                                        
                                                              
assert(isequal(size(mu),size(sd),size(applicable),size(observed),size(ratio)));
[n,j]=size(mu);screenStage=reshape(screenStage,1,[]);mass=mass(:);
assert(numel(screenStage)==j&&size(stageCost,1)==n&&size(stageCost,2)==3);
assert(all(isfinite(stageCost)&stageCost>0,'all')&&all(isfinite(mass)&mass>0));
assert(all(isfinite(mu),'all')&&all(isfinite(sd)&sd>0,'all'));
applicable=logical(applicable);observed=logical(observed)&applicable;
assert(all(isfinite(ratio(observed))&ratio(observed)>=0));
knownFail=any(observed&ratio>1+1e-10,2);unknown=applicable&~observed;
z=mu./sd;p=0.5*erfc(z/sqrt(2));p=max(min(p,1-1e-12),1e-12);
p(~applicable|observed&ratio<=1+1e-10)=1;p(observed&ratio>1+1e-10)=0;
                                                        
beta=1.96;a=abs(z);rho=0.5*(erfc((a-beta)/sqrt(2))-erfc((a+beta)/sqrt(2)));
rho=max(0,min(1,rho));rho(~unknown)=0;
relaxed=min(1,(1+rho).*p);lp=log(max(p,realmin));ld=log(max(relaxed,realmin));
logD=sum(ld,2);expectedCost=zeros(n,1);
for stage=1:3
 before=applicable&screenStage<stage;
 expectedCost=expectedCost+stageCost(:,stage).*exp(sum(lp.*before,2));
end
expectedCost=max(expectedCost,1e-9);score=logD;
if isfinite(bestMass)
 improvement=max(bestMass-mass,0)/bestMass;
 score=score+log(max(improvement,realmin));score(improvement<=0)=-Inf;
end
if costAware,score=score-log(expectedCost);end
score(knownFail)=-Inf;
detail=struct('MarginalPass',p,'BoundaryBandProbability',rho,'RelaxedMarginalFactor',relaxed,...
 'LogDynamicFeasibilityFactor',logD,'ExpectedIncrementalCost_s',expectedCost,...
 'KnownInfeasible',knownFail,'UnknownApplicableCounts',sum(unknown,2),'Beta',beta,'Kind',string(kind));
end
