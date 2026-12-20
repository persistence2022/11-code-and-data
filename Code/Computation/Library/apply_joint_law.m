function [model,audit]=apply_joint_law(model,scenario)
                                                                           
                                                                             
if ~isfield(scenario,'scope'),scenario.scope='declared_physical_ends';end
if ~isfield(scenario,'axes'),scenario.axes='ry';end
if ~isfield(scenario,'alpha'),scenario.alpha=0;end
assert(ismember(string(scenario.scope),["declared_physical_ends"]));
assert(ismember(string(scenario.axes),["ry","ry_rz"]));
validateattributes(scenario.alpha,{'numeric'},{'scalar','real','nonnegative','nonnan'});
assert(isfield(model,'members'),'Joint:PhysicalMembers','Physical member metadata is required.');
axisIDs=2;if strcmp(scenario.axes,'ry_rz'),axisIDs=[2 3];end
original=model;columnNodes=[];
for m=model.members
 if strcmp(m.group,'lattice_leg'),columnNodes=[columnNodes,m.n1,m.n2];end            
end
columnNodes=unique(columnNodes);jointRows={};count=0;
for ie=1:numel(model.elements)
 e=model.elements(ie);m=model.members([model.members.parent_id]==e.parent_id);assert(isscalar(m));
 v=struct('alpha_i',[Inf Inf Inf],'alpha_j',[Inf Inf Inf],'reference_length_m',m.physical_length_m);
 if e.release_i_ry,v.alpha_i(2)=0;end
 if e.release_j_ry,v.alpha_j(2)=0;end
 if ismember(string(e.group),["lattice_brace","lattice_crossbar"])
  for en=1:2
   node=e.n1;field='alpha_i';if en==2,node=e.n2;field='alpha_j';end
   isPhysical=ismember(node,[m.n1 m.n2]);isColumn=ismember(node,columnNodes);
   flag=e.release_i_ry;if en==2,flag=e.release_j_ry;end
   selected=isPhysical&&flag;
   if selected
    v.(field)(axisIDs)=scenario.alpha;count=count+1;
    jointRows{count,1}=table(ie,e.parent_id,string(e.group),e.panel,en,node,m.physical_length_m,...
      scenario.alpha,string(scenario.axes),string(scenario.scope),...
      'VariableNames',{'Element','Parent','Group','Panel','End','Node','ReferenceLength_m','Alpha','Axes','ConnectionScope'});
   end
  end
 end
 model.elements(ie).joint=v;
end
upper=find(~startsWith(string({model.elements.group}),'lattice_'));
for ie=reshape(upper,1,[])
 e=rmfield(model.elements(ie),'joint');assert(isequaln(e,original.elements(ie)));
 assert(all(isinf([model.elements(ie).joint.alpha_i model.elements(ie).joint.alpha_j])));
end
assert(isequaln(model.nodes,original.nodes)&&isequaln(model.rigid_links,original.rigid_links)&&isequaln(model.point_masses,original.point_masses));
audit=struct('Scenario',scenario,'Connections',vertcat(jointRows{:}),'SelectedPhysicalEnds',count,...
 'ReferenceLength','Physical parent length; independent of FE mesh subdivision',...
 'StiffnessConvention','Bending k=alpha*E*I/Lref; alpha=Inf is an exact tie; alpha=0 releases only selected axes',...
 'EvidenceStatus','Dimensionless assumed sensitivity, not measured or calibrated joint stiffness',...
 'Columns','Unchanged continuous connections','UpperSystem','Unchanged coordinates, sections, mass, rigid graph and connections');
model.metadata.r4_joint_scenario=rmfield(audit,'Connections');
end
