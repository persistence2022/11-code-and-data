function [record,state]=evaluate_candidate(design,option,config,requestedStages,state)
                                                                                     
                                                                     
if nargin<4||isempty(requestedStages),requestedStages=0:3;end
if nargin<5,state=[];end
assert(all(ismember(requestedStages,0:3))&&numel(unique(requestedStages))==numel(requestedStages));
requestedStages=reshape(requestedStages,1,[]);order=[];
for target=requestedStages
 deps=target;if target>=1,deps=[0,1];if target>=2,deps=[deps,target];end,end
 for x=deps,if ~ismember(x,order),order(end+1)=x;end,end            
end
callTimer=tic;cacheHits=false(1,4);newStages=false(1,4);
stopEarly=isfield(config,'stop_on_exact_failure')&&config.stop_on_exact_failure;
[catalog,design.connection,connectionAudit]=connection_catalog(config.baseCatalog,design.connection,option);
assert(ismember(config.alpha,config.registeredAlphaScenarios),'Computation:AlphaScenario','Unregistered alpha');connectionAudit.Alpha=config.alpha;folder=fullfile(config.runRoot,string(design.id));
inputSHA=input_identity(design,config);
if isempty(state)
 assert(~isfolder(folder),'Computation:OutputExists','Fresh candidate output required; resume through returned state only.');mkdir(folder);
else
 assert(strcmp(state.record.input_sha256,inputSHA),'Computation:Cache','Input identity changed');
end
names=["GrossNormalStress","CHS_Dt","PhysicalFullSpanSlenderness","ConditionalSLS","FrequencyGap","FrequencyFirst","ElasticBuckling10OverEta",...
 "FatigueLeg","FatigueBrace","FatigueCrossbar","FlangeBolt","FlangePlateBending","FlangePlateShear","GussetBolt","GussetCentralPlate","GussetCoverPlates"]';
stages=[1,0,1,1,1,1,3,2,2,2,2,2,2,2,2,2]';
record=struct('id',design.id,'design',design,'input_sha256',inputSHA,'code_sha256',config.codeSHA,'scope','Full beam Hessian with independent cut and hub ultimate load ensembles, conditional cut-source serviceability checks and nominal fatigue screening.',...
 'full_code_qualification',false,'stage_cost_s',zeros(1,4),'completed_stage',-1,'status','COMPUTING');
record.screens=table(names,stages,nan(16,1),false(16,1),true(16,1),repmat("unobserved",16,1),...
 'VariableNames',{'Name','SourceStage','ExactRatio','Observed','Applicable','Status'});
if string(design.topology)=="X1"
 record.screens.Applicable(10)=false;record.screens.Observed(10)=true;record.screens.ExactRatio(10)=0;record.screens.Status(10)="exactly_satisfied_by_absence";
end
completed=false(1,4);model=[];meta=struct();result=[];continuous=[];
if ~isempty(state)
 record=state.record;model=state.model;meta=state.meta;result=state.result;continuous=state.continuous;completed=state.completed;
end
for stage=order
 if stopEarly&&any(record.screens.Applicable&record.screens.Observed&record.screens.ExactRatio>1+1e-10),break;end
 if completed(stage+1)
  cacheHits(stage+1)=true;continue;
 end
 timer=tic;
 switch stage
  case 0
   [base,geometry,upperCheck]=build_tower(config.parameters,config.upper,design);
   layout=connection_layout(base,design.connection,catalog);assert(layout.GeometryPass,'Computation:DetailGeometry','Declared connection package spacing invalid');
   graphAudit=validate_graph(base,layout,upperCheck);
   [base,ledger]=apply_connection_mass(base,layout,struct());
   scenario=struct('id','declared_ry','scope','declared_physical_ends','axes','ry','alpha',config.alpha);
   [model,connections]=apply_joint_law(base,scenario);
   meta=struct('geometry',geometry,'upperCheck',upperCheck,'layout',layout,'graphAudit',graphAudit,'ledger',ledger,'connections',connections);
   lat=model.elements(startsWith(string({model.elements.group}),'lattice_'));
   ratio=max([lat.outer_diameter_m]./[lat.thickness_m])/(100*235/355);record=setScreen(record,2,ratio);
   record.mass_kg=ledger.SpecifiedComponentObjective_kg;record.graph_audit=graphAudit;
   meta.connectionInput=connectionAudit;record.connection_input=rmfield(connectionAudit,'Table');
   record.connection_thickness_mm=connectionAudit.Table.Thickness_mm';
   record.connection_design_normal_mpa=connectionAudit.Table.DesignNormal_MPa';
   record.connection_design_shear_mpa=connectionAudit.Table.DesignShear_MPa';record.connection_yield_mpa=connectionAudit.Table.Yield_MPa';
   record.connection_counts=[layout.DTJCount,layout.CTJCount,layout.FlangePairCount];record.defined_plate_mass_kg=layout.DefinedPlateMass_kg;
   record.mass_ledger=rmfield(ledger,'MassNodes');
   record.full_model_dynamic_mass_kg=model.metadata.total_dynamic_mass_kg;
   record.connection_features=record.connection_thickness_mm;
   if layout.CTJCount==0,record.connection_features(3:4)=0;end
   record.connection_feature_applicable=[true,true,layout.CTJCount>0,layout.CTJCount>0];
   writetable(connectionAudit.Table,fullfile(folder,'connection_inputs.csv'));writetable(ledger.MassNodes,fullfile(folder,'connection_mass_nodes.csv'));
   writejson(fullfile(folder,'mass_ledger.json'),record.mass_ledger);
   record.applicability=struct('CrossbarPresent',any(string({model.members.group})=="lattice_crossbar"),'UnqualifiedCenterKinds',{layout.UnqualifiedCenterKinds});
  case 1
   pre=solve_modes(model,"",6);
   [model,wind]=attach_cut_loads(model,struct('fundamental_frequency_hz',pre.Frequencies.Frequency_Hz(1),'preliminary_result',pre));
   unit=fatigue_unit_cases(model);template=model.cases(1);
   for j=1:numel(unit)
    c=template;c.id=unit(j).id;c.nodal=unit(j).nodal;c.gravity_m_s2=[0,0,0];c.gravity_groups={};c.element_loads_global_N_m=zeros(0,4);model.cases(end+1)=c;
   end
   for j=1:numel(model.cases)
    if startsWith(model.cases(j).id,'CUT_'),model.cases(j).gravity_groups=cellstr(unique([string(model.cases(j).gravity_groups(:));"lattice_connection"],'stable'))';end
   end
   assert(numel(model.cases)==71);[model,hubLedger]=attach_hub_union(model,config.hubSource);meta.hubLedger=hubLedger;
   record.total_case_count=numel(model.cases);writejson(fullfile(folder,'hub_load_ledger.json'),hubLedger);
   result=solve_structure(model,"",0);
   result.Frequencies=pre.Frequencies;result.Modes=pre.Modes;result.FullModes=pre.FullModes;
   result.Audit.max_modal_relative_residual=pre.Audit.max_modal_relative_residual;
   assert(result.Audit.max_static_relative_residual<1e-7&&result.Audit.max_modal_relative_residual<1e-7);
   [continuous,continuousAudit]=continuous_envelopes(model,result,"");
   [sections,sectionRows]=section_metrics(model,continuous);
   [upperStressRatio,upperStressRows]=upper_stress_ratio(model,continuous);
   record.upper_gross_stress_ratio=upperStressRatio;record.lattice_gross_stress_ratio=sections.normal_stress_ratio;
   sections.normal_stress_ratio=max(sections.normal_stress_ratio,upperStressRatio);writetable(upperStressRows,fullfile(folder,'upper_stress_screens.csv'));
   record.hub_uls_diagnostics=hub_observables(model,result);
   record.conditional_sls_scope='Cut-source conditional SLS only; extreme hub-load displacement is diagnostic, not operational SLS';
   [~,frequency]=rated_frequency_checks(result.Frequencies.Frequency_Hz,9.57,.05,.05);
   dis=result.Displacements;sl=dis(startsWith(dis.Case,'CUT_SLS_')&dis.Node==model.key_nodes.hub,:);
   record=setScreen(record,[1,3,4,5,6],[sections.normal_stress_ratio,sections.full_span_slenderness_ratio,max(hypot(sl.Ux_m,sl.Uy_m))/2.4,...
    .05/max(frequency.MinimumWorstRelativeGap,1e-8),frequency.RatedToFirstModeWorstRatio/.95]);
   record.frequencies_hz=result.Frequencies.Frequency_Hz;record.solver_audit=result.Audit;
   meta.wind=wind;meta.continuousAudit=continuousAudit;meta.sectionRows=sectionRows;
   meta.gravityLedger=gravity_ledger(model,meta.ledger);
   serial=model;for j=1:numel(serial.cases),serial.cases(j).nodal=num2cell(serial.cases(j).nodal,2);end
   writejson(fullfile(folder,'model.json'),serial);writetable(sectionRows,fullfile(folder,'section_screens.csv'));
  case 2
   fatigue=fatigue_fullmember_bound(fatigue_evaluate(model,result,config.fatigue,""),config.fatigue);
   checks=check_connections(model,result.EndActions,meta.layout,catalog);
   ratio=reshape(fatigue.ConservativeSumRequiredFAT_MPa,1,[])./config.referenceFatigue;
   record=setScreen(record,8:10,ratio);record=setScreen(record,11:16,checks.Ratios);
   record.fatigue_required_mpa=reshape(fatigue.ConservativeSumRequiredFAT_MPa,1,[]);
   meta.fatigue=fatigue;meta.connectionChecks=checks;
   writetable(checks.Controls,fullfile(folder,'connection_controls.csv'));
   writejson(fullfile(folder,'fatigue_demand.json'),struct('RequiredFAT_MPa',record.fatigue_required_mpa,'FixedReferenceFAT_MPa',config.referenceFatigue));
  case 3
   cache=full_stability_prepare(model,result.SystemCache);ids=string({model.cases.id});
   [uls,uniqueLedger]=unique_ultimate_cases(model);meta.uniqueLoadLedger=uniqueLedger;
   record.unique_ultimate_case_count=numel(uls);writetable(uniqueLedger,fullfile(folder,'ultimate_deduplication.csv'));
   [stability,detail]=full_stability_evaluate(cache,result,uls,struct('n_modes',1,'compute_locality',false,'store_modes',true));
   [eta,ix]=min(stability.EtaMin);H=full_stress_operator(model,result,cache,stability.Case(ix));
   interval=first_branch_interval(cache.kr,H,eta,.02,10);
   assert(interval.RelativeWidth<=.02000001&&eta>=interval.Lower*(1-1e-10)&&eta<=interval.Upper*(1+1e-10));
   assert(max(stability.MaxEigenResidual)<1e-6);
   record=setScreen(record,7,10/eta);record.eta_min=eta;record.eta_control_case=stability.Case(ix);
   cutRows=startsWith(stability.Case,'CUT_ULS_');hubRows=startsWith(stability.Case,'HUBSRC_');
   record.eta_cut=min(stability.EtaMin(cutRows));record.eta_hub=min(stability.EtaMin(hubRows));
   record.eta_hub_g110=min(stability.EtaMin(contains(stability.Case,'_G110')));record.eta_hub_g135=min(stability.EtaMin(contains(stability.Case,'_G135')));
   record.first_branch_interval=interval;record.max_eigen_residual=max(stability.MaxEigenResidual);
   meta.stability=stability;writetable(stability,fullfile(folder,'stability.csv'));
   if config.exportNativeReference
    caseID=record.eta_control_case;ci=find(ids==caseID);si=find(stability.Case==caseID);assert(isscalar(ci)&&isscalar(si));
    ref=struct('Case',caseID,'NodeCoordinates_m',model.nodes,'PhysicalNodeU_UR',full(reshape(result.FullU(1:6*size(model.nodes,1),ci),6,[])'),...
     'Frequency_Hz',result.Frequencies.Frequency_Hz,'PhysicalNodalModes',full(result.FullModes(1:6*size(model.nodes,1),:)),...
     'EtaFirst',stability.EtaMin(si),'CriticalPhysicalMode',full(detail.cases{si}.PhysicalModes(1:6*size(model.nodes,1),1)),...
     'ModelJSON_SHA256',file_sha256(fullfile(folder,'model.json')),'Units','m,rad,Hz,dimensionless','CodeSHA256',config.codeSHA,...
     'CandidateID',design.id,'InputSHA256',inputSHA,'SelectionScope','Predeclared development verification, feasible outcome not required');
    writejson(fullfile(folder,'abaqus_reference.json'),ref);
   end
 end
 record.stage_cost_s(stage+1)=toc(timer);completed(stage+1)=true;record.completed_stage=max(find(completed)-1);record.completed_stages=find(completed)-1;record.status='COMPUTED';
 newStages(stage+1)=true;
 record.conditionally_feasible=all(record.screens.Observed|~record.screens.Applicable)&&all(record.screens.ExactRatio(record.screens.Applicable)<=1+1e-10);
 record.total_stage_cost_s=sum(record.stage_cost_s);
 if stage==0
  inputFile=fullfile(folder,'stage0_inputs.mat');assert(~isfile(inputFile));
  stage0=struct('record',record,'model',model,'SourceScope','Input-only physical model and only stage0 observations; immutable before any FE response');
  save(inputFile,'stage0','-v7');
 end
 writejson(fullfile(folder,'summary.json'),rmfield(record,'screens'));writetable(record.screens,fullfile(folder,'screens.csv'));
 fprintf('COMPUTATION %s stage%d %.3fs observed%d buckling_ratio_10_over_eta=%.6g\n',design.id,stage,record.stage_cost_s(stage+1),sum(record.screens.Observed),record.screens.ExactRatio(7));
 if stopEarly&&any(record.screens.Applicable&record.screens.Observed&record.screens.ExactRatio>1+1e-10)
  record=callAccounting(record,callTimer,cacheHits,newStages,true);break;
 end
end
stopped=stopEarly&&any(record.screens.Applicable&record.screens.Observed&record.screens.ExactRatio>1+1e-10);
record=callAccounting(record,callTimer,cacheHits,newStages,stopped);
state=struct('record',record,'model',model,'meta',meta,'result',result,'continuous',continuous,'completed',completed);
trace=struct('record',record,'model',model,'completed',completed);save(fullfile(folder,'trace.mat'),'trace','-v7');
writejson(fullfile(folder,'summary.json'),rmfield(record,'screens'));
if all(completed)&&config.retainFullState,save(fullfile(folder,'full_state.mat'),'state','-v7');end
end

function r=callAccounting(r,timer,cacheHits,newStages,stopped)
r.call_elapsed_s=toc(timer);r.call_cache_hit_by_stage=cacheHits;r.call_newly_computed_by_stage=newStages;
r.stopped_on_observed_exact_failure=stopped;r.call_new_stage_compute_s=sum(r.stage_cost_s(newStages));
end

function r=setScreen(r,index,value)
for k=1:numel(index)
 i=index(k);if ~r.screens.Applicable(i),continue;end
 assert(isfinite(value(k))&&value(k)>=0,'Computation:Screen','Applicable exact ratio is nonfinite');
 r.screens.ExactRatio(i)=value(k);r.screens.Observed(i)=true;
 if value(k)<=1+1e-10,r.screens.Status(i)="exact_pass";else,r.screens.Status(i)="exact_fail";end
end
end
function writejson(p,v)
payload=jsonencode(denseValues(v),PrettyPrint=true);tmp=string(p)+".pending";
fid=fopen(tmp,'w','n','UTF-8');assert(fid>0);fprintf(fid,'%s',payload);fclose(fid);movefile(tmp,p,'f');
end
function v=denseValues(v)
if isnumeric(v)||islogical(v),v=full(v);
elseif isstruct(v),names=fieldnames(v);for j=1:numel(v),for k=1:numel(names),v(j).(names{k})=denseValues(v(j).(names{k}));end,end
elseif iscell(v),for j=1:numel(v),v{j}=denseValues(v{j});end
end
end
function v=shaText(s)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(unicode2native(char(s),'UTF-8'));v=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
