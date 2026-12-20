function [model,audit,upperCheck]=build_tower(parameters,upperPath,design)
                                                          
                                                                       
if nargin<3,design=struct();end

                                                                                               
if nargin<2||isempty(upperPath),upperPath=computation_input('upper_reference_module.json');end
u=jsondecode(fileread(upperPath));assert(strcmp(u.schema_version,'upper-reference'));
if nargin<1||isempty(parameters),parameters=computation_input('parameters.json');end
                                                                           
                                                                         
                                      
[lower,~]=build_lattice(parameters,design);
keepElement=find(startsWith(string({lower.elements.group}),'lattice_'));
keepMember=find(startsWith(string({lower.members.group}),'lattice_'));
keepNode=unique([[lower.elements(keepElement).n1],[lower.elements(keepElement).n2]])';
map=zeros(size(lower.nodes,1),1);map(keepNode)=1:numel(keepNode);
model=lower;model.nodes=lower.nodes(keepNode,:);model.elements=lower.elements(keepElement);model.members=lower.members(keepMember);
for j=1:numel(model.elements),model.elements(j).n1=map(model.elements(j).n1);model.elements(j).n2=map(model.elements(j).n2);end
emap=zeros(numel(lower.elements),1);emap(keepElement)=1:numel(keepElement);
for j=1:numel(model.members)
    model.members(j).n1=map(model.members(j).n1);model.members(j).n2=map(model.members(j).n2);model.members(j).element_ids=reshape(emap(model.members(j).element_ids),1,[]);
end
model.fixed_nodes=map(lower.fixed_nodes);topNodes=map(lower.key_nodes.lattice_top);
lowerCount=size(model.nodes,1);elementCount=numel(model.elements);memberCount=numel(model.members);
assert(isequal(reshape([u.nodes.module_id],[],1),(1:numel(u.nodes))'));
upperNodes=reshape([u.nodes.xyz_m],3,[])';model.nodes=[model.nodes;upperNodes];
upperMap=(lowerCount+1:lowerCount+size(upperNodes,1))';
for j=1:numel(u.elements)
    e=u.elements(j);
    assert(~any(e.release),'Model:UpperRelease','Authoritative upper tube must remain continuous.');
    q=struct('n1',upperMap(e.n1),'n2',upperMap(e.n2),'outer_diameter_m',e.outer_diameter_m,'thickness_m',e.thickness_m, ...
        'young_pa',e.young_pa,'shear_pa',e.shear_pa,'density_kg_m3',e.density_kg_m3,'mass_factor',1,'gravity_mass_factor',1, ...
        'local_y',reshape(e.local_y,1,3),'release_i_ry',false,'release_j_ry',false,'parent_id',memberCount+e.segment,'group','tube','panel',e.segment);
    model.elements(end+1)=q;
end
for j=1:numel(u.segments)
    s=u.segments(j);q=struct('parent_id',memberCount+s.segment,'n1',upperMap(s.n1),'n2',upperMap(s.n2),'group','tube', ...
        'panel',s.segment,'section_group',0,'physical_length_m',s.length_m,'element_ids',reshape(elementCount+s.element_ids,1,[]), ...
        'bottom_diameter_m',s.bottom_diameter_m,'top_diameter_m',s.top_diameter_m,'thickness_m',s.thickness_m, ...
        'local_y',[0,1,0],'release_i_ry',false,'release_j_ry',false);
    model.members(end+1)=q;
end
model.point_masses=struct('node',{},'mass_kg',{},'inertia_kg_m2',{},'group',{});
for j=1:numel(u.point_masses)
    q=u.point_masses(j);model.point_masses(end+1)=struct('node',upperMap(q.node),'mass_kg',q.mass_kg,'inertia_kg_m2',reshape(q.inertia_kg_m2,1,3),'group',q.group);
end
model.rigid_links=struct('master',{},'slave',{});
for j=1:numel(u.rigid_links)
    q=u.rigid_links(j);
    if q.slave>0,slave=upperMap(q.slave);
    else
        delta=max(abs(model.nodes(topNodes,:)-reshape(q.external_slave_xyz_m,1,3)),[],2);which=find(delta<1e-10);
        assert(numel(which)==1,'Model:Interface','A referenced transition attachment does not match the independently generated lattice top.');slave=topNodes(which);
    end
    model.rigid_links(end+1)=struct('master',upperMap(q.master),'slave',slave);
end
model.key_nodes=struct('cut',upperMap(u.key_nodes.cut),'hub',upperMap(u.key_nodes.hub),'tube_top',upperMap(u.key_nodes.tube_top),'lattice_top',reshape(topNodes,1,[]));
for j=1:numel(model.cases)
    v=model.cases(j).nodal;
    for k=1:size(v,1)
        old=v(k,1);
        if old==lower.key_nodes.cut,v(k,1)=model.key_nodes.cut;
        elseif old==lower.key_nodes.hub,v(k,1)=model.key_nodes.hub;
        elseif map(old)>0,v(k,1)=map(old);
        else,error('Model:LoadNode','Unexpected provisional upper load node.');end
    end
    model.cases(j).nodal=v;
end
                                                                
beam=0;gravity=0;bare=0;groups=struct();
for j=1:numel(model.elements)
    e=model.elements(j);L=norm(model.nodes(e.n2,:)-model.nodes(e.n1,:));A=pi*(e.outer_diameter_m^2-(e.outer_diameter_m-2*e.thickness_m)^2)/4;
    steel=A*L*e.density_kg_m3;amount=steel*e.mass_factor;beam=beam+amount;gravity=gravity+steel*e.gravity_mass_factor;
    if ~isfield(groups,e.group),groups.(e.group)=0;end;groups.(e.group)=groups.(e.group)+amount;
    if startsWith(e.group,'lattice_'),bare=bare+steel;end
end
point=sum([model.point_masses.mass_kg]);
for j=1:numel(model.point_masses),q=model.point_masses(j);if ~isfield(groups,q.group),groups.(q.group)=0;end;groups.(q.group)=groups.(q.group)+q.mass_kg;end
audit=lower.metadata;audit.generator='build_tower';audit.analysis_revision='declared_full_tower';
audit.source_authority=u.authority;audit.upper_reference_model_path=u.source_model_path;audit.upper_reference_model_sha256=u.source_model_sha256;
audit.upper_module_sha256=sha256(upperPath);audit.upper_mesh_contract=u.mesh_contract;audit.upper_element_count=numel(u.elements);audit.upper_segment_count=numel(u.segments);
audit.node_count=size(model.nodes,1);audit.element_count=numel(model.elements);audit.physical_member_count=numel(model.members);
audit.lattice_steel_mass_kg=bare;audit.beam_dynamic_mass_kg=beam;audit.beam_gravity_mass_kg=gravity;audit.point_mass_kg=point;
audit.total_dynamic_mass_kg=beam+point;audit.total_gravity_mass_kg=gravity+point;audit.mass_by_group_kg=groups;
audit.node_groups=[lower.metadata.node_groups(keepNode);reshape({u.nodes.component},[],1)];
for j=1:numel(audit.face_checks)
    audit.face_checks(j).corner_nodes=reshape(map(audit.face_checks(j).corner_nodes),1,[]);audit.face_checks(j).centre_node=map(audit.face_checks(j).centre_node);
end
audit.interpretation='The assembled tower combines the lattice geometry, the reference tube and the rotor-nacelle assembly.';
audit.provisional_upper_discarded=true;model.metadata=audit;
                                                                           
rows=zeros(numel(u.elements),12);
for j=1:numel(u.elements)
    a=u.elements(j);b=model.elements(elementCount+j);D=b.outer_diameter_m;t=b.thickness_m;
    A=pi*(D^2-(D-2*t)^2)/4;I=pi*(D^4-(D-2*t)^4)/64;
    coordinate=max(abs(model.nodes([b.n1,b.n2],:)-upperNodes([a.n1,a.n2],:)),[],'all');
    values=[coordinate,abs(D-a.outer_diameter_m),abs(t-a.thickness_m),abs(A-a.area_m2),abs(I-a.iy_m4),abs(2*I-a.j_m4), ...
        abs(b.young_pa-a.young_pa),abs(b.shear_pa-a.shear_pa),abs(b.density_kg_m3-a.density_kg_m3)];
    rows(j,:)=[a.source_element_id,elementCount+j,values,all(values<1e-10)];
end
upperCheck=array2table(rows,'VariableNames',{'SourceElement','R2Element','CoordinateError_m','DiameterError_m','ThicknessError_m','AreaError_m2','IyError_m4','JError_m4','YoungError_Pa','ShearError_Pa','DensityError_kg_m3','Passed'});
assert(all(upperCheck.Passed)&&abs(groups.tube-u.tube_mass_kg)<1e-7,'Model:UpperMismatch','Upper reference geometry, section or mass mismatch.');
assert(numel(model.rigid_links)==numel(u.rigid_links)&&point==u.point_mass_kg,'Model:UpperMismatch','Point masses or rigid assembly mismatch.');
assert(numel(unique([model.rigid_links.slave]))==numel(model.rigid_links),'Model:Rigid','A rigid slave has multiple masters.');
used=unique([[model.elements.n1],[model.elements.n2],[model.rigid_links.master],[model.rigid_links.slave],[model.point_masses.node]]);
assert(isequal(used,1:size(model.nodes,1)),'Model:UnusedNodes','Replacement left unused provisional nodes.');
model=declare_member_contracts(model);
audit=model.metadata;check_geometry_input(model);
end
function value=sha256(path)
fid=fopen(path,'rb');c=onCleanup(@()fclose(fid));bytes=fread(fid,inf,'*uint8');digest=java.security.MessageDigest.getInstance('SHA-256');digest.update(bytes);
value=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2)',1,[]));
end
