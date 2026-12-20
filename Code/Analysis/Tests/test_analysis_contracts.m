function report=test_analysis_contracts(newOutputDirectory)
                                                                         
assert(~isfolder(newOutputDirectory));mkdir(newOutputDirectory);identity=analysis_bootstrap();
[C,truth,cost]=fixture();P=struct('GPOptions',gp_options(),'MaxQueries',16,'CostCutoffs_s',[900 1800 2700],...
 'MassTolerance_kg',1e-7,'RandomContinuationSeedOffset',100000);
analysis_validate_catalogue(C);[init,audit]=analysis_initial_ids(C,C.DiscoveryMask,83001);
assert(numel(unique(C.Family(init)))==12&&~audit.BalancedPackageFallbackUsed);
for package=reshape(C.PackageOrder,1,[]),assert(sum(C.ConnectionPackage(init)==package)==3);end
states=cell(5,1);methods=["Mass","Random","FrozenARD","UpdatedARD","UpdatedGeometry"];
for k=1:5
 evaluator=analysis_make_replay_evaluator(C,truth,cost);states{k}=analysis_run_search(C,evaluator,methods(k),83001,P);
 assert(isequal(states{k}.InitialIDs,init)&&~any(C.TestMask(states{k}.IDs)));
 assert(all(states{k}.Y(:,4)==1.2));                                                                  
end
assert(isequal(states{3}.FrozenPosteriorTrainingIDs,init));
assert(numel(states{4}.IDs)>12&&isempty(states{4}.FrozenPosteriorTrainingIDs));
hidden=truth;hidden(C.TestMask,:)=999;eval2=analysis_make_replay_evaluator(C,hidden,cost);
again=analysis_run_search(C,eval2,'UpdatedARD',83001,P);assert(isequal(states{4}.IDs,again.IDs));
plan=analysis_transfer_plan(C,2026101803);assert(height(plan)==160);
for graph=["N","V","X2","X3"]
 for package=reshape(C.PackageOrder,1,[]),assert(sum(plan.Role=="source"&plan.Topology==graph&plan.ConnectionPackage==package)==6);end
end
dummy=struct('Method','synthetic','Seed',1,'CumulativeQueryEquivalent_s',[100;300;1200],...
 'BestMass_kg',[NaN;200;100],'CommonPreparation_s',50,'MassOptimalityCertificate',[false;false;true],'StopReason','query_cap');
[t,~]=analysis_cost_endpoints(dummy,100,[200 500 1500]);
assert(isequal(t.HasVerifiedFeasible,[false;true;true]));
assert(max(abs(t.NormalizedLoss-[1;.5;0]))<1e-14);
assert(max(abs(t.NormalizedLossAUC-[1;.8;.5]))<1e-14);
assert(t.LastCompletedPaidCost_s(2)==300&&t.FirstCrossingOvershoot_s(2)==700);
dummy.BestMass_kg(:)=NaN;[none,~]=analysis_cost_endpoints(dummy,100,500);assert(none.NormalizedLoss==1&&none.NormalizedLossAUC==1);
[undefined,~]=analysis_cost_endpoints(dummy,NaN,500);assert(isnan(undefined.NormalizedLoss)&&isnan(undefined.NormalizedLossAUC));
eval3=analysis_make_replay_evaluator(C,truth,cost);E=eval3(init(1));E.NumericalFailure=true;
a=analysis_validate_observation(E,C,init(1));assert(~a.KnownInfeasible&&~a.CertifiedFeasible);
early=truth;early(init(1),2)=2;e=analysis_make_replay_evaluator(C,early,cost);E=e(init(1));
assert(E.CompletedStage==1&&all(isnan(E.Ratio(3:4)))&&~any(E.Observed(3:4))&&all(E.StageCost_s(3:4)==0));
absent=C;absent.Applicable(init(1),4)=false;ya=truth;ya(init(1),4)=NaN;
e=analysis_make_replay_evaluator(absent,ya,cost);E=e(init(1));a=analysis_validate_observation(E,absent,init(1));assert(a.CertifiedFeasible);
assert(analysis_mass_certificate(C,[1;2],[true;true],C.Mass(3),1e-7));
assert(~analysis_mass_certificate(C,[1;2],[true;false],C.Mass(3),1e-7));
bad=C;bad.Truth=truth;threw=false;try analysis_validate_catalogue(bad);catch,threw=true;end;assert(threw);
report=struct('Pass',true,'ImplementationOnly',true,'NewFESolves',0,'NoFormalDataRead',true,...
 'Checks',{{'shared paid initialization','package/family balance','fixed-test isolation','frozen training set',...
 'observed stage labels','source balance','completion-time loss/AUC','no-solution/undefined','numerical failure distinction',...
 'early-stop labels and costs','inapplicable screen conjunction','certificate requires all lighter rejections','no vault in selector'}},...
 'DependencyIdentity',identity);
analysis_write_json_new(fullfile(newOutputDirectory,'report.json'),report);
end

function [C,Y,cost]=fixture()
topos=["N";"V";"X1";"X2";"X3";"Lambda"];packs=["B00";"B10";"B01";"B11"];n=48*24;
id=strings(n,1);family=id;topology=id;package=id;search=false(n,1);F=zeros(n,4);k=0;
for f=1:48
 for g=1:6
  for p=1:4
   k=k+1;family(k)=sprintf('SYN%03d',f);topology(k)=topos(g);package(k)=packs(p);id(k)=family(k)+"_"+topos(g)+"_"+packs(p);
   search(k)=f<=32;F(k,:)=[f/48,g/6,p/4,sin(f+p)];
  end
 end
end
C=struct('ID',id,'Family',family,'Topology',topology,'ConnectionPackage',package,'TopologyOrder',topos,'PackageOrder',packs,...
 'Mass',1000+(1:n)','FGeometry',F,'FAugmented',[F,F(:,1).*F(:,3)],'Applicable',true(n,4),...
 'BaseRatio',[.5*ones(n,1),nan(n,3)],'ScreenStage',[0 1 2 3],'DiscoveryMask',search,'TestMask',~search,...
 'PilotStageCost',repmat([2 1 3],6,1),'Preparation_s',50);
Y=repmat([.5 .7 .8 1.2],n,1);cost=repmat([.1 2 1 3],n,1);
end
