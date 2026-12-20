function state=confirmation_run_search(C,evaluator,method,seed,P)
                                                                            
                                                                    
                                                                              
analysis_validate_catalogue(C);method=string(method);
assert(ismember(method,["Mass","Random","FrozenARD","UpdatedARD","UpdatedGeometry"]));
integration=isfield(P,'ImplementationIntegrationOnly')&&P.ImplementationIntegrationOnly;
initialN=12;
if integration
 assert(~isfield(P,'FormalExecutionApproved')||~P.FormalExecutionApproved,'Analysis:Integration','Integration cannot be formally approved');
 initialN=numel(P.IntegrationInitialIDs);assert(initialN>=2&&initialN<12);
end
assert(P.MaxQueries>=initialN&&all(diff(P.CostCutoffs_s)>0)&&P.CostCutoffs_s(1)>0);
assert(isequal(reshape(P.GPOptions.RefreshEveryQueries,1,[]),12));
baseObserved=isfinite(C.BaseRatio)&C.Applicable;
eligible=C.DiscoveryMask(:)&~any(baseObserved&C.BaseRatio>1+1e-10,2);
if integration
 initial=reshape(P.IntegrationInitialIDs,[],1);assert(numel(unique(initial))==initialN&&all(eligible(initial)));
 initialAudit=struct('ImplementationIntegrationOnly',true,'InitialCount',initialN,'ActualMotherFamilies',numel(unique(C.Family(initial))),...
  'Scope','Small real-development interface check; shared mother family is preserved, no performance inference');
else
 [initial,initialAudit]=confirmation_initial_ids(C,eligible,seed);
end
random=RandStream('mt19937ar','Seed',seed+P.RandomContinuationSeedOffset);
F=C.FAugmented;if method=="UpdatedGeometry",F=C.FGeometry;end
n=P.MaxQueries;j=size(C.Applicable,2);ids=zeros(n,1);Y=nan(n,j);observed=false(n,j);
feasible=false(n,1);failed=false(n,1);numerical=false(n,1);certificate=false(n,1);
best=nan(n,1);stageCost=zeros(n,4);selectorElapsed=zeros(n,1);oracleWall=zeros(n,1);
cumulative=nan(n,1);measured=nan(n,1);kind=strings(n,1);tuning=cell(n,1);records=cell(n,1);
relative=ones(1,size(F,2));frozenMu=[];frozenSD=[];frozenTraining=[];
completed=0;stop="query_cap";incumbent=Inf;
for it=1:n
 if it>initialN&&cumulative(it-1)>=max(P.CostCutoffs_s),stop="cost_budget";break;end
 timer=tic;
 available=find(eligible&~ismember((1:numel(C.ID))',ids(1:it-1)));
 if it>initialN&&isfinite(incumbent),available=available(C.Mass(available)<incumbent-P.MassTolerance_kg);end
 if isempty(available)
  if completed>0&&certificate(completed),stop="mass_certificate";else,stop="no_available_candidates";end
  break;
 end
 if it<=initialN
  next=initial(it);kind(it)="shared_initial";
 elseif method=="Mass"
  [~,order]=sortrows(table(C.Mass(available),string(C.ID(available))),[1 2]);next=available(order(1));kind(it)="mass_order";
 elseif method=="Random"
  next=available(randi(random,numel(available)));kind(it)="uniform_random";
 else
  old=ids(1:it-1);y=Y(1:it-1,:);y(:,C.ScreenStage==0)=NaN;
  if method=="FrozenARD"
   if isempty(frozenMu)
    frozenTraining=initial;train=Y(1:initialN,:);train(:,C.ScreenStage==0)=NaN;
    [relative,tuning{it}]=gp_tune_partial_ard(F(initial,:),C.Topology(initial),train,C.Family(initial),P.GPOptions);
    allSearch=find(C.DiscoveryMask);[m,s]=gp_partial_gp(F(initial,:),C.Topology(initial),train,F(allSearch,:),C.Topology(allSearch),relative,P.GPOptions);
    frozenMu=nan(numel(C.ID),j);frozenSD=frozenMu;frozenMu(allSearch,:)=m;frozenSD(allSearch,:)=s;
   end
   mu=frozenMu(available,:);sd=frozenSD(available,:);
  else
   if mod(it-initialN-1,P.GPOptions.RefreshEveryQueries)==0
    [relative,tuning{it}]=gp_tune_partial_ard(F(old,:),C.Topology(old),y,C.Family(old),P.GPOptions);
   end
   [mu,sd]=gp_partial_gp(F(old,:),C.Topology(old),y,F(available,:),C.Topology(available),relative,P.GPOptions);
  end
  [ok,topoIndex]=ismember(string(C.Topology(available)),string(C.TopologyOrder));assert(all(ok));
  cost=C.PilotStageCost(topoIndex,:);kind(it)="exploitation";
  if mod(it-initialN,4)==0,kind(it)="boundary_standard";end
  [score,~]=gp_acquisition_scores(mu,sd,C.Applicable(available,:),baseObserved(available,:),C.BaseRatio(available,:),...
   C.ScreenStage,C.Mass(available),incumbent,cost,kind(it),true);
  assert(any(isfinite(score)),'Analysis:Score','No finite acquisition');
  [~,order]=sortrows(table(-score,string(C.ID(available))),[1 2]);next=available(order(1));
 end
 selectorElapsed(it)=toc(timer);
 assert(eligible(next)&&~C.TestMask(next)&&~ismember(next,ids(1:it-1)));
 E=evaluator(next);audit=analysis_validate_observation(E,C,next);
 ids(it)=next;Y(it,:)=reshape(E.Ratio,1,[]);observed(it,:)=reshape(E.Observed,1,[]);
 Y(it,~observed(it,:)|~C.Applicable(next,:))=NaN;
 stageCost(it,:)=reshape(E.StageCost_s,1,[]);oracleWall(it)=E.MeasuredWall_s;
 feasible(it)=audit.CertifiedFeasible;failed(it)=audit.KnownInfeasible;numerical(it)=audit.NumericalFailure;
 if feasible(it),incumbent=min(incumbent,C.Mass(next));end
 if isfinite(incumbent),best(it)=incumbent;end
 certificate(it)=analysis_mass_certificate(C,ids(1:it),failed(1:it),incumbent,P.MassTolerance_kg);
 cumulative(it)=C.Preparation_s+sum(stageCost(1:it,2:4),'all')+sum(selectorElapsed(1:it));
 measured(it)=C.Preparation_s+sum(oracleWall(1:it))+sum(selectorElapsed(1:it));
 records{it}=struct('ID',string(E.ID),'CompletedStage',E.CompletedStage,'Audit',audit);completed=it;
 if isfield(P,'CheckpointPath')&&strlength(string(P.CheckpointPath))>0
  checkpoint=struct('Method',method,'Seed',seed,'IDs',ids(1:it),'Y',Y(1:it,:),'Cost_s',cumulative(1:it),...
   'SelectorElapsed_s',selectorElapsed(1:it),'StageCosts_s',stageCost(1:it,:),'Records',{records(1:it)});
  save(P.CheckpointPath,'checkpoint','-v7');
 end
 if numerical(it),stop="numerical_failure_halt";break;end
 if it>=initialN&&certificate(it),stop="mass_certificate";break;end
end
assert(completed>=1);q=1:completed;
state=struct('Method',method,'Seed',seed,'IDs',ids(q),'Y',Y(q,:),'Observed',observed(q,:),...
 'Feasible',feasible(q),'ExactInfeasible',failed(q),'NumericalFailure',numerical(q),...
 'BestMass_kg',best(q),'MassOptimalityCertificate',certificate(q),'StageCosts_s',stageCost(q,:),...
 'SelectorElapsed_s',selectorElapsed(q),'MeasuredOracleWall_s',oracleWall(q),...
 'CumulativeQueryEquivalent_s',cumulative(q),'ReplayLookupAndSelector_s',measured(q)-C.Preparation_s,...
 'Acquisition',kind(q),'Tuning',{tuning(q)},'Records',{records(q)},'InitialIDs',initial,...
 'InitialAudit',initialAudit,'FrozenPosteriorTrainingIDs',frozenTraining,'StopReason',stop,...
 'InitialCount',initialN,'ImplementationIntegrationOnly',integration,...
 'CommonPreparation_s',C.Preparation_s,'MaximumQueryBudget',P.MaxQueries,'CostCutoffs_s',P.CostCutoffs_s,...
 'CostMeaning','Stored paid stage costs from the new formal FE runs plus measured replay selector/training elapsed and common preparation; not fresh end-to-end FE wall time');
end
