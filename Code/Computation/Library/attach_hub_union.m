function [model,ledger]=attach_hub_union(model,source)
                                                                             
base=model;rows=cell(2,1);n0=numel(model.cases);
for j=1:2
 sf=[1.1,1.35];[hub,L]=hub_load_model(base,source,sf(j));
 assert(isequaln(hub.nodes,base.nodes)&&isequaln(hub.elements,base.elements)&&isequaln(hub.point_masses,base.point_masses)&&isequaln(hub.rigid_links,base.rigid_links));
 model.cases=[model.cases,hub.cases];rows{j}=L;
end
assert(numel(unique(string({model.cases.id})))==numel(model.cases));
ledger=struct('SourceHeight_m',177.5,'OriginalCases',n0,'AddedHubCases',numel(model.cases)-n0,...
 'K_M_inputs_unchanged',true,'GravityParameters',[1.1 1.35],'ScenarioLedgers',{rows},...
 'Interpretation','Independent ultimate event sets; actual source six-vectors; no extra RNA gravity; no upper distributed aerodynamic/inertial reconstruction');
model.metadata.r8_union_protocol='independent_cut_hub_union';
end
