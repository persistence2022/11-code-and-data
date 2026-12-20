function report=test_analysis_catalogue_contracts(newOutputDirectory)
                                                                             
assert(~isfolder(newOutputDirectory));mkdir(newOutputDirectory);
[registry,contract]=analysis_feature_registry();assert(height(registry)==49&&sum(registry.InGeometry)==37);
assert(all(registry.InAugmented)&&numel(unique(registry.Name))==49);
source=analysis_read_json(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))),'Data','Analysis','Prepared','catalogue','feature_registry.json'));
published=struct2table(source.Columns);
for column=["Name","Block","Unit","InputSourceOrFormula","AbsenceRule"]
 assert(isequal(string(published.(column)),string(registry.(column))));
end
assert(isequal(published.InGeometry,registry.InGeometry)&&isequal(published.InAugmented,registry.InAugmented));
[D,stage0]=fixture();roots=fullfile(newOutputDirectory,'synthetic_records');mkdir(roots);
designsPath=fullfile(newOutputDirectory,'synthetic_designs.json');analysis_write_json_new(designsPath,D);D=analysis_read_json(designsPath);
for i=1:2
 stage0{i}.record.design=D(i);stage0{i}.record.design.connection.plate_option='baseline';
 folder=fullfile(roots,D(i).id);mkdir(folder);tmp=stage0{i};saveArtifact(fullfile(folder,'stage0_inputs.mat'),tmp);
end
[C,built]=analysis_prepare_catalogue(designsPath,roots,fullfile(newOutputDirectory,'catalogue'),repmat([2 1 3],6,1));
assert(built.Pass&&isequal(size(C.FGeometry),[2 37])&&isequal(C.FGeometry,C.FAugmented(:,1:37)));
assert(C.PreparationStage0_s==.25&&C.TestPreparationStage0_s==.5);
assert(~C.Applicable(2,10)&&all(isnan(C.BaseRatio(:,C.ScreenStage>0)),'all'));
assert(all(C.FGeometry(2,[13 14 17 18 21 22 25 26])==0));                                       
assert(all(C.FAugmented(2,46:49)==0)&&C.FGeometry(2,37)==0);
changed=stage0{2};changed.record.connection_design_normal_mpa(3:4)=999;
changed.record.connection_design_shear_mpa(3:4)=999;changed.record.connection_yield_mpa(3:4)=999;
[f,a]=analysis_features_from_stage0(D(2),changed.model,changed.record);assert(isequal(f,C.FGeometry(2,:))&&isequal(a,C.FAugmented(2,:)));
bad=stage0{1};bad.record.screens.Observed(1)=true;bad.record.screens.ExactRatio(1)=.5;
assertThrows(@()analysis_features_from_stage0(D(1),bad.model,bad.record),'future labels');
bad=stage0{1};bad.record.stage_cost_s(2)=1;
assertThrows(@()analysis_features_from_stage0(D(1),bad.model,bad.record),'future stage cost');
                                                                      
other=fullfile(newOutputDirectory,'trace_only');mkdir(other);
for i=1:2
 folder=fullfile(other,D(i).id);mkdir(folder);trace=stage0{i};save(fullfile(folder,'trace.mat'),'trace','-v7');
end
assertThrows(@()analysis_prepare_catalogue(designsPath,other,fullfile(newOutputDirectory,'must_not_exist'),repmat([2 1 3],6,1)),'no full-trace fallback');
report=struct('Pass',true,'ImplementationOnly',true,'NewFESolves',0,'NoFormalResponsesRead',true,...
 'Checks',{{'49 fixed registered columns','37 identical shared basic columns','new immutable artifact catalogue',...
 'search/test preparation separated','absent CTJ strength and descriptor masks','unused absent strength invariance',...
 'future response rejection','future stage-cost rejection','no trace fallback'}},'FeatureContract',contract);
analysis_write_json_new(fullfile(newOutputDirectory,'report.json'),report);
end
function saveArtifact(path,value),stage0=value;save(path,'stage0','-v7');end
function assertThrows(fn,description)
failed=false;try fn();catch,failed=true;end;assert(failed,'Analysis:Test','Expected rejection: %s',description);
end
function [D,artifacts]=fixture()
d=struct('id','SYN001_N_B00','family','SYN001','partition','discovery','topology','N','connection_package','B00',...
 'bottom_diameter_m',24,'shape_exponent',1.6,'panel_count',8,...
 'sections',struct('leg',[.97*ones(8,1),[.032;.032;.028;.028;.028;.024;.024;.024]],'brace',[.42 .01],'crossbar',[.3 .01]),...
 'connection',struct('flange_bolt_count',32,'gusset_set','18_6','dtj_central_t_mm',36,'dtj_cover_t_mm',20,'ctj_central_t_mm',20,'ctj_cover_t_mm',10));
D=repmat(d,2,1);D(2).id='SYN002_X1_B00';D(2).family='SYN002';D(2).partition='fixed_test';D(2).topology='X1';
names=["GrossNormalStress","CHS_Dt","PhysicalFullSpanSlenderness","ConditionalSLS","FrequencyGap","FrequencyFirst",...
 "ElasticBuckling10OverEta","FatigueLeg","FatigueBrace","FatigueCrossbar","FlangeBolt","FlangePlateBending",...
 "FlangePlateShear","GussetBolt","GussetCentralPlate","GussetCoverPlates"]';
stages=[1 0 1 1 1 1 3 2 2 2 2 2 2 2 2 2]';artifacts=cell(2,1);
for k=1:2
 normalized=D(k);normalized.connection.plate_option='baseline';ratio=nan(16,1);ratio(2)=.5;observed=false(16,1);observed(2)=true;app=true(16,1);
 if k==2,ratio(10)=0;observed(10)=true;app(10)=false;end
 S=table(names,stages,ratio,observed,app,'VariableNames',{'Name','SourceStage','ExactRatio','Observed','Applicable'});
 cross=k==1;th=[36 20 20 10];if ~cross,th(3:4)=0;end
 r=struct('id',D(k).id,'design',normalized,'completed_stage',0,'completed_stages',0,'stage_cost_s',[k*.25 0 0 0],...
 'screens',S,'mass_kg',2000,'defined_plate_mass_kg',100,'input_sha256',repmat(char(96+k),1,64),'code_sha256',repmat('d',1,64),...
 'connection_features',th,'connection_design_normal_mpa',[295 305 305 305],...
 'connection_design_shear_mpa',[170 175 175 175],'connection_yield_mpa',[335 345 345 345],...
 'connection_feature_applicable',[true true cross cross],'connection_counts',[8 4*cross 4]);
 groups=["lattice_leg","lattice_brace","lattice_crossbar"];if ~cross,groups=groups(1:2);end
 members=struct('group',{},'physical_length_m',{},'construction_span_m',{},'bottom_diameter_m',{},'thickness_m',{},'element_ids',{});
 for j=1:numel(groups),members(j)=struct('group',char(groups(j)),'physical_length_m',10,'construction_span_m',10,...
   'bottom_diameter_m',.5,'thickness_m',.02,'element_ids',j);end
 elements=repmat(struct('young_pa',210e9,'density_kg_m3',7850),numel(groups),1);
 model=struct('members',members,'elements',elements);artifacts{k}=struct('record',r,'model',model);
end
end
