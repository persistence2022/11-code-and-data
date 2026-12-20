function report=test_dpof_contracts()
mu=[-8;-2;0;.5;3;8];sd=ones(size(mu));app=true(size(mu));obs=false(size(mu));r=nan(size(mu));
cost=repmat([2 3 5],6,1);mass=(11:16)';
[s,d]=dpof_acquisition_scores(mu,sd,app,obs,r,1,mass,Inf,cost,"dpof",true);
cdf=@(x).5*erfc(-x/sqrt(2));p=max(1e-12,min(1-1e-12,cdf(-mu)));
rho=cdf(1.96-mu)-cdf(-1.96-mu);direct=min(1,(1+rho).*p);
assert(max(abs(d.RelaxedMarginalFactor-direct))<2e-15);
assert(max(abs(d.ExpectedIncrementalCost_s-(2+8*p)))<1e-13);
assert(max(abs(exp(s)-direct./(2+8*p)))<1e-14);
[s2,d2]=dpof_acquisition_scores(mu,sd,app,obs,r,1,mass,20,cost,"dpof",true);
assert(max(abs(exp(s2)-exp(s).*(20-mass)/20))<1e-14);
assert(isequal(d.ExpectedIncrementalCost_s,d2.ExpectedIncrementalCost_s));
[~,base]=gp_acquisition_scores(mu,sd,app,obs,r,1,mass,20,cost,"exploitation",true);
assert(isequal(d.MarginalPass,base.MarginalPass));assert(isequal(d.ExpectedIncrementalCost_s,base.ExpectedIncrementalCost_s));
obs(:)=true;r(:)=.8;r(2)=1.1;app(3)=false;
[s3,d3]=dpof_acquisition_scores(mu,sd,app,obs,r,1,mass,Inf,cost,"dpof",true);
assert(d3.RelaxedMarginalFactor(1)==1&&d3.RelaxedMarginalFactor(3)==1);
assert(isinf(s3(2))&&s3(2)<0);assert(d3.BoundaryBandProbability(1)==0);
[s4,~]=dpof_acquisition_scores(0,1,true,false,NaN,1,20,20,[2 3 5],"dpof",true);assert(s4==-Inf);
                                                                                     
[s5,d5]=dpof_acquisition_scores([0 0 0],ones(1,3),true(1,3),[true false false],[.5 NaN NaN],[0 1 2],10,Inf,[2 3 5],"dpof",true);
assert(abs(d5.ExpectedIncrementalCost_s-(2+3*.5+5*.25))<1e-14&&isfinite(s5));
assert(all(d.RelaxedMarginalFactor>=d.MarginalPass));
report=struct('Pass',true,'Checks',12,'Scope','Pure algebra, masks, exact mass, raw-probability cost and no-incumbent contracts; no response data');
end
