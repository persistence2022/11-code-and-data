function report=check_computation_contracts(outputDirectory,config)
                                                                             
t=tic;mkdir(outputDirectory);checks=struct();
T=table(["b";"a";"b";"a"],[1;1;1;1],[2;1;1;2],'VariableNames',{'Case','Element','End'});
ix=end_action_index(T,["a";"b"],1);checks.SingletonMap=isequal(ix.Rows{1},[2;4])&&isequal(ix.Rows{2},[3;1]);assert(checks.SingletonMap);
bad=T;bad.End(4)=1;rejected=false;try,end_action_index(bad,["a";"b"],1);catch e,rejected=strcmp(e.identifier,'Computation:EndMap');end
checks.DuplicateRejected=rejected;assert(rejected);
c=[3 -2 7 .4 -.2 -5 .9 .3 2];d=[-2 4 3 .2 .1 1 -.8 .5 -1];L=2.3;
A=beam_full_geometric(L,c(1:2),c(3:5),c(6:8),c(9));B=beam_full_geometric(L,d(1:2),d(3:5),d(6:8),d(9));
v=c+d;C=beam_full_geometric(L,v(1:2),v(3:5),v(6:8),v(9));
checks.FullHessianLinearity=norm(C-A-B,'fro')/max(norm(C,'fro'),1);checks.FullHessianSymmetry=norm(A-A','fro')/max(norm(A,'fro'),1);
assert(checks.FullHessianLinearity<2e-12&&checks.FullHessianSymmetry<2e-12);
rejected=false;try,full_stability_evaluate(struct(),struct(),"test",struct('include_rigid_curvature',false));catch e,rejected=strcmp(e.identifier,'Computation:UnsupportedRigidCurvature');end
checks.UnsupportedFlagRejected=rejected;assert(rejected);
D=jsondecode(fileread(computation_input('designs.json')));d=D(find(string({D.id})=="S2F046_X1_B01",1));
[~,d.connection]=connection_catalog(config.baseCatalog,d.connection,'cover130');
a=input_identity(d,config);changed=config;changed.fatigue.damage_target=changed.fatigue.damage_target*1.01;
b=input_identity(d,changed);checks.FatigueConfigurationChangesIdentity=~strcmp(a,b);assert(checks.FatigueConfigurationChangesIdentity);
forms=["N","V","X1","X2","X3","Lambda"];graph=cell(6,1);
for j=1:6
 d=D(find(string({D.id})=="S2F001_"+forms(j)+"_B00",1));assert(~isempty(d));
 cfg=config;cfg.runRoot=fullfile(outputDirectory,'input_checks');
 [record,state]=evaluate_candidate(d,'baseline',cfg,0);graph{j}=struct('CandidateID',d.id,'Mass_kg',record.mass_kg,'CompletedStage',record.completed_stage,'GraphPass',state.meta.graphAudit.Pass);clear state
 assert(record.completed_stage==0&&all(record.stage_cost_s(2:4)==0)&&all(~record.screens.Observed(record.screens.Applicable&record.screens.SourceStage>0)));
end
report=struct('Pass',true,'Scope','Algebra, identity and six input-only graph checks; no static/modal/stability FE solves',...
 'Checks',checks,'Graphs',{graph},'ImplementationSHA256',config.codeSHA,'Elapsed_s',toc(t),'MATLAB',version);
end
