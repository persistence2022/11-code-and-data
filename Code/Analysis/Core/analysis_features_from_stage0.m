function [basic,augmented,audit]=analysis_features_from_stage0(design,model,record)
                                                                             
assert(record.completed_stage==0&&all(record.stage_cost_s(2:4)==0),'Analysis:FeatureLeakage','Stage0 record required');
S=record.screens;assert(~any(S.Applicable&S.Observed&S.SourceStage>0),'Analysis:FeatureLeakage','Future response present');
z=((1:design.panel_count)'-.5)/design.panel_count;t=design.sections.leg(:,2);
geometry=[design.bottom_diameter_m,design.shape_exponent,design.panel_count,...
 mean(t(z<.25)),mean(t(z>=.25&z<.625)),mean(t(z>=.625)),...
 reshape(design.sections.brace,1,[]),reshape(design.sections.crossbar,1,[])];
present=logical(reshape(record.connection_feature_applicable,1,[]));assert(numel(present)==4);
th=reshape(record.connection_features,1,[]);normal=reshape(record.connection_design_normal_mpa,1,[]);
shear=reshape(record.connection_design_shear_mpa,1,[]);fy=reshape(record.connection_yield_mpa,1,[]);
assert(all(th(~present)==0));normal(~present)=0;shear(~present)=0;fy(~present)=0;
ix=find(string(S.Name)=="CHS_Dt");assert(isscalar(ix)&&S.SourceStage(ix)==0&&S.Observed(ix)&&S.Applicable(ix));
crossbar=any(string({model.members.group})=="lattice_crossbar");
assert(isequal(present,[true true crossbar crossbar]));
basic=[geometry,th,normal,shear,fy,double(present),reshape(record.connection_counts,1,[]),...
 record.mass_kg/1000,record.defined_plate_mass_kg/1000,S.ExactRatio(ix),double(crossbar)];
assert(numel(basic)==37&&all(isfinite(basic)));
groups=["lattice_leg","lattice_brace","lattice_crossbar"];derived=zeros(1,12);raw=struct();
for j=1:3
 members=model.members(strcmp({model.members.group},groups(j)));offset=(j-1)*4;
 if isempty(members)
  raw.(groups(j))=struct('Present',false,'Mass_kg',0,'MinimumPinnedEuler_N',0,'MaximumNominalSlenderness',0,'ConstructionMemberEAoverL_Nperm',0);continue;
 end
 len=[members.physical_length_m];span=[members.construction_span_m];D=[members.bottom_diameter_m];tt=[members.thickness_m];
 assert(all(len>0&span>0&D>2*tt&tt>0));
 A=pi/4*(D.^2-(D-2*tt).^2);I=pi/64*(D.^4-(D-2*tt).^4);E=zeros(size(A));rho=E;
 for k=1:numel(members)
  e=model.elements(members(k).element_ids(1));E(k)=e.young_pa;rho(k)=e.density_kg_m3;
 end
 assert(all(E>0&rho>0));mass=sum(rho.*A.*len);euler=min(pi^2*E.*I./span.^2);
 slender=max(span./sqrt(I./A));axial=sum((E.*A./span).*(len./span));
 derived(offset+(1:4))=log1p([mass/1000,euler/1e6,slender/100,axial/1e9]);
 raw.(groups(j))=struct('Present',true,'Mass_kg',mass,'MinimumPinnedEuler_N',euler,...
  'MaximumNominalSlenderness',slender,'ConstructionMemberEAoverL_Nperm',axial);
end
augmented=[basic derived];assert(numel(augmented)==49&&all(isfinite(augmented)));
audit=struct('InputsOnly',true,'NoFESolutionUsed',true,'BasicColumns',37,'AugmentedColumns',49,...
 'RawDescriptors',raw,'CTJAbsentStrengthMaskApplied',~present(3),'TopologySuppliedSeparately',true);
end
