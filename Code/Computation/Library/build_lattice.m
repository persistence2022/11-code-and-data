function [model,audit] = build_lattice(parameters,design)
                                                                              
                                                                             
                                                                              
                                                                             
if nargin<2,design=struct();end
if ischar(parameters)||isstring(parameters)
    sourcePath=char(parameters);parameters=jsondecode(fileread(sourcePath));
else
    sourcePath='provided parameter struct';
end
assert(isstruct(parameters)&&isscalar(parameters),'FreshModel:Parameters','Parameters must be one struct.');
required={'material','lattice','upper_tube','transition','equipment','loads'};
for k=1:numel(required),assert(isfield(parameters,required{k}),'FreshModel:Parameters','Missing parameter branch %s.',required{k});end
mat=parameters.material;lat=parameters.lattice;
assert(isfield(parameters,'connections'),'FreshModel:Connections','An explicit connection contract is required.');
joint=parameters.connections;
assert(isfield(joint,'central_x_rotational_condition')&&strcmp(joint.central_x_rotational_condition,'continuous'), ...
    'FreshModel:Connections','Resolve the central X idealization explicitly as continuous before using this implementation.');
assert(isfield(joint,'top_horizontal_ring')&&isscalar(joint.top_horizontal_ring)&&~joint.top_horizontal_ring, ...
    'FreshModel:Connections','This implementation requires an explicit false top_horizontal_ring choice.');
assert(isfield(parameters.upper_tube,'top_to_hub_connection')&&strcmp(parameters.upper_tube.top_to_hub_connection,'rigid_offset'), ...
    'FreshModel:Connections','Resolve the source tube-top gap explicitly as rigid_offset.');
E=number(mat,'young_pa');nu=number(mat,'poisson_ratio');rho=number(mat,'density_kg_m3');
assert(E>0&&rho>0&&nu>-1&&nu<.5,'FreshModel:Material','Invalid elastic material.');G=E/(2*(1+nu));
topology=char(option(design,'topology','X3'));
assert(ismember(topology,{'N','V','X1','X2','X3','Lambda'}),'Computation:ReservedTopology','Unknown declared topology.');
edgeCount=option(design,'n_legs',4);
assert(edgeCount==4,'FreshModel:Interface','This source interface supports four legs only.');
H=option(design,'lattice_height_m',number(lat,'height_m'));
db=option(design,'bottom_diameter_m',number(lat,'bottom_diameter_m'));
dt=option(design,'top_diameter_m',number(lat,'top_diameter_m'));
ns=option(design,'panel_count',number(lat,'panel_count'));
mesh=option(design,'max_element_length_m',1);
rotation=option(design,'corner_rotation_deg',number(lat,'corner_rotation_deg'));
factor=option(design,'lattice_mass_factor',number(lat,'mass_factor'));
gravityFactor=option(design,'lattice_gravity_mass_factor',1.0);
assert(all(isfinite([H,db,dt,ns,mesh,rotation,factor,gravityFactor]))&&H>0&&db>=dt&&dt>0&&ns>=1&&ns==fix(ns)&&mesh>0&&factor>0&&gravityFactor>0, ...
    'FreshModel:Geometry','Invalid geometry, mesh or mass multiplier.');
assert(abs(H-number(lat,'height_m'))<1e-9&&abs(dt-number(lat,'top_diameter_m'))<1e-9, ...
    'FreshModel:Interface','Changing lattice height or top diameter requires a new sourced transition interface.');
layout=char(option(design,'panel_spacing','equal_height'));
if isfield(design,'panel_heights_m')
    heights=reshape(design.panel_heights_m,1,[]);
    assert(numel(heights)==ns&&all(heights>0)&&abs(sum(heights)-H)<1e-9,'FreshModel:Panels','Invalid custom panel heights.');
    z=[0,cumsum(heights)];layout='explicit_heights';
elseif strcmp(layout,'equal_height')
    z=linspace(0,H,ns+1);
elseif strcmp(layout,'equal_diagonal_angle')
    if abs(db-dt)<1e-12,z=linspace(0,H,ns+1);
    else,r=linspace(0,1,ns+1);diameters=db*(dt/db).^r;z=H*(db-diameters)/(db-dt);end
else
    error('FreshModel:Panels','Unknown panel spacing %s.',layout);
end
z(1)=0;z(end)=H;shape=option(design,'shape_exponent',1);
assert(isfinite(shape)&&shape>0);
diameters=dt+(db-dt)*(1-z/H).^shape;
leg=sourceLegSections(lat,z,H);
brace=repmat(sectionPair(lat.brace_section),ns,1);
crossbar=repmat(sectionPair(lat.crossbar_section),ns,1);
if isfield(design,'sections')
    leg=designSections(design.sections,'leg',leg,ns);
    brace=designSections(design.sections,'brace',brace,ns);
    crossbar=designSections(design.sections,'crossbar',crossbar,ns);
end
leg(:,2)=leg(:,2)*option(design,'leg_thickness_scale',1);
assertSections(leg);assertSections(brace);assertSections(crossbar);

nodes=zeros(0,3);nodeGroups=cell(0,1);elements=struct([]);members=struct([]);
links=struct('master',{},'slave',{});masses=struct('node',{},'mass_kg',{},'inertia_kg_m2',{},'group',{});
theta=deg2rad(rotation)+(0:3)*pi/2;
levelNodes=zeros(ns+1,4);
for p=1:ns+1
    for c=1:4,levelNodes(p,c)=newNode([diameters(p)/2*cos(theta(c)),diameters(p)/2*sin(theta(c)),z(p)],'lattice_leg');end
end
faceChecks=struct([]);crossZ=zeros(ns,1);memberAngles=[];
if ismember(topology,{'N','V'})
                                                                        
                                                                          
                                                                        
 crossZ=nan(ns,1);
 for p=1:ns
  low=nodes(levelNodes(p,:),:);high=nodes(levelNodes(p+1,:),:);
  for c=1:4
   addMember(levelNodes(p,c),levelNodes(p+1,c),leg(p,:),leg(p,1),'lattice_leg',p,3*p-2,[],false,false,factor);
  end
  for side=1:4
   next=mod(side,4)+1;a=low(side,:);b=low(next,:);d=high(side,:);
   normal=cross(b-a,d-a);normal=normal/norm(normal);centre=mean([a;b;high(next,:);d],1);
   if dot(normal,[centre(1:2),0])<0,normal=-normal;end
   planeError=max(abs(([a;b;high(next,:);d]-a)*normal'));
   assert(planeError<1e-9,'Computation:NFace','Nonplanar N face');
   if strcmp(topology,'V')&&mod(side,2)==0,bi=levelNodes(p,next);bj=levelNodes(p+1,side);else,bi=levelNodes(p,side);bj=levelNodes(p+1,next);end
   addMember(bi,bj,brace(p,:),brace(p,1),'lattice_brace',p,3*p-1,normal,true,true,factor);
   addMember(levelNodes(p+1,side),levelNodes(p+1,next),crossbar(p,:),crossbar(p,1),'lattice_crossbar',p,3*p,normal,true,true,factor);
   delta=high(next,:)-low(side,:);memberAngles(end+1)=atan2d(abs(delta(3)),norm(delta(1:2)));
  end
 end
elseif ismember(topology,{'X1','X2','Lambda'})
 crossZ=nan(ns,1);
 for p=1:ns
  low=nodes(levelNodes(p,:),:);high=nodes(levelNodes(p+1,:),:);
  for c=1:4
   addMember(levelNodes(p,c),levelNodes(p+1,c),leg(p,:),leg(p,1),'lattice_leg',p,3*p-2,[],false,false,factor);
  end
  for side=1:4
   next=mod(side,4)+1;a=low(side,:);b=low(next,:);c=high(next,:);d=high(side,:);
   normal=cross(b-a,d-a);normal=normal/norm(normal);centreMean=mean([a;b;c;d],1);
   if dot(normal,[centreMean(1:2),0])<0,normal=-normal;end
   assert(max(abs(([a;b;c;d]-a)*normal'))<1e-9,'Computation:Face','Nonplanar face');
   if strcmp(topology,'Lambda')
    apex=newNode((c+d)/2,'lattice_apex');
    for endpoint=levelNodes(p,[side,next])
     addMember(endpoint,apex,brace(p,:),brace(p,1),'lattice_brace',p,3*p-1,normal,true,true,factor);
     delta=nodes(apex,:)-nodes(endpoint,:);memberAngles(end+1)=atan2d(abs(delta(3)),norm(delta(1:2)));
    end
    addMember(levelNodes(p+1,side),apex,crossbar(p,:),crossbar(p,1),'lattice_crossbar',p,3*p,normal,true,false,factor);
    addMember(apex,levelNodes(p+1,next),crossbar(p,:),crossbar(p,1),'lattice_crossbar',p,3*p,normal,false,true,factor);
   else
    uv=[(c-a)',-(d-b)']\(b-a)';first=a+uv(1)*(c-a);second=b+uv(2)*(d-b);
    assert(norm(first-second)<1e-9&&all(uv>0)&all(uv<1),'Computation:Crossing','Invalid X crossing');
    centre=(first+second)/2;crossZ(p)=centre(3);centerNode=newNode(centre,'lattice_joint');
    for endpoint=[levelNodes(p,side),levelNodes(p,next),levelNodes(p+1,side),levelNodes(p+1,next)]
     addMember(centerNode,endpoint,brace(p,:),brace(p,1),'lattice_brace',p,3*p-1,normal,false,true,factor);
     delta=nodes(endpoint,:)-centre;memberAngles(end+1)=atan2d(abs(delta(3)),norm(delta(1:2)));
    end
    if strcmp(topology,'X2')
     addMember(levelNodes(p+1,side),levelNodes(p+1,next),crossbar(p,:),crossbar(p,1),'lattice_crossbar',p,3*p,normal,true,true,factor);
    end
   end
  end
 end
else
for p=1:ns
    low=nodes(levelNodes(p,:),:);high=nodes(levelNodes(p+1,:),:);
                                                                          
                                                                        
    a=low(1,:);b=low(2,:);c=high(2,:);d=high(1,:);
    uv=[(c-a)',-(d-b)']\(b-a)';
    first=a+uv(1)*(c-a);second=b+uv(2)*(d-b);
    assert(norm(first-second)<1e-9&&all(uv>0)&all(uv<1),'FreshModel:Intersection','Diagonals do not intersect inside the panel.');
    f=uv(1);assert(abs(f-diameters(p)/(diameters(p)+diameters(p+1)))<1e-12,'FreshModel:Intersection','Trapezoid crossing identity failed.');
    crossZ(p)=first(3);columnMid=zeros(1,4);
    for c=1:4,columnMid(c)=newNode(low(c,:)+f*(high(c,:)-low(c,:)),'lattice_leg');end
    for c=1:4
        addMember(levelNodes(p,c),columnMid(c),leg(p,:),leg(p,1),'lattice_leg',p,3*p-2,[],false,false,factor);
        addMember(columnMid(c),levelNodes(p+1,c),leg(p,:),leg(p,1),'lattice_leg',p,3*p-2,[],false,false,factor);
    end
    for side=1:4
        next=mod(side,4)+1;
        a=low(side,:);b=low(next,:);c=high(next,:);d=high(side,:);
        normal=cross(b-a,d-a);normal=normal/norm(normal);
        centreMean=mean([a;b;c;d],1);
        if dot(normal,[centreMean(1:2),0])<0,normal=-normal;end
        planeError=max(abs(([a;b;c;d]-a)*normal'));
        uv=[(c-a)',-(d-b)']\(b-a)';
        x1=a+uv(1)*(c-a);x2=b+uv(2)*(d-b);centre=(x1+x2)/2;
        intersectionError=norm(x1-x2);
        collinearError=max(norm(cross(centre-a,c-a))/norm(c-a),norm(cross(centre-b,d-b))/norm(d-b));
        assert(max([planeError,intersectionError,collinearError,abs(centre(3)-crossZ(p))])<1e-9, ...
            'FreshModel:Face','Nonplanar face, kinked diagonal or inconsistent crossing elevation.');
        centreNode=newNode(centre,'lattice_joint');
        q=struct('panel',p,'side',side,'corner_nodes',[levelNodes(p,side),levelNodes(p,next),levelNodes(p+1,next),levelNodes(p+1,side)], ...
            'centre_node',centreNode,'normal',normal,'plane_error_m',planeError,'intersection_error_m',intersectionError, ...
            'collinearity_error_m',collinearError,'crossing_fraction',uv(1),'crossing_z_m',centre(3));
        if isempty(faceChecks),faceChecks=q;else,faceChecks(end+1)=q;end            
        for endpoint=[levelNodes(p,side),levelNodes(p,next),levelNodes(p+1,side),levelNodes(p+1,next)]
            addMember(centreNode,endpoint,brace(p,:),brace(p,1),'lattice_brace',p,3*p-1,normal,false,true,factor);
            delta=nodes(endpoint,:)-centre;
            memberAngles(end+1)=atan2d(abs(delta(3)),norm(delta(1:2)));            
        end
        for endpoint=columnMid([side,next])
            addMember(centreNode,endpoint,crossbar(p,:),crossbar(p,1),'lattice_crossbar',p,3*p,normal,false,true,factor);
        end
    end
end

end

                                                                       
                                                                        
segments=parameters.upper_tube.segments;
assert(~isempty(segments),'FreshModel:Tube','Upper tube source segments are missing.');
cutZ=number(parameters.loads,'cut_z_m');transitionTop=number(parameters.transition,'upper_z_m');
assert(abs(cutZ-transitionTop)<1e-9&&cutZ>H,'FreshModel:Transition','Load elevation must equal transition top.');
cut=newNode([0,0,cutZ],'interface');
lastZ=cutZ;tubeTop=cut;
for k=1:numel(segments)
    s=segments(k);za=number(s,'bottom_z_m');zb=number(s,'top_z_m');
    da=number(s,'bottom_diameter_m');dbTube=number(s,'top_diameter_m');thick=number(s,'thickness_m');
    assert(abs(za-lastZ)<1e-9&&zb>za&&min(da,dbTube)>2*thick,'FreshModel:Tube','Tube source segments must be contiguous and valid.');
    ni=newNode([0,0,za],'tube');nj=newNode([0,0,zb],'tube');
    addMember(ni,nj,[da,thick],dbTube,'tube',k,0,[],false,false,1);
    lastZ=zb;tubeTop=nj;
end
for slave=levelNodes(end,:),addLink(cut,slave);end
tpCG=vector(parameters.transition,'cg_xyz_m',3);tpMass=number(parameters.transition,'mass_kg');
tpNode=newNode(tpCG,'transition');addLink(cut,tpNode);addMass(tpNode,tpMass,vector(parameters.transition,'inertia_kg_m2',3),'transition');
hubXYZ=vector(parameters.equipment,'hub_xyz_m',3);hub=newNode(hubXYZ,'equipment');
addLink(hub,tubeTop);
equipment=parameters.equipment.point_masses;
for k=1:numel(equipment)
    entry=equipment(k);node=newNode(vector(entry,'xyz_m',3),'equipment');
    addLink(hub,node);addMass(node,number(entry,'mass_kg'),vector(entry,'inertia_kg_m2',3),'equipment');
end
assert(all([masses.mass_kg]>=0),'FreshModel:Mass','Negative point mass.');
validateRigidGraph(links,size(nodes,1));

g=number(parameters.loads,'gravity_m_s2');assert(g>0,'FreshModel:Gravity','Gravity must be a positive magnitude.');
probeF=option(design,'probe_force_N',1e6);probeT=option(design,'probe_torque_Nm',1e6);
assert(probeF>0&&probeT>0,'FreshModel:Probe','Probe loads must be positive.');
cases=struct('id',{},'nodal',{},'gravity_m_s2',{},'gravity_groups',{});
addCase('HUB_FX',[hub,probeF,0,0,0,0,0],[0,0,0],{});
addCase('HUB_FY',[hub,0,probeF,0,0,0,0],[0,0,0],{});
addCase('HUB_MZ',[hub,0,0,0,0,0,probeT],[0,0,0],{});
addCase('SELF_WEIGHT',zeros(0,7),[0,0,-g],{'all'});
sourceCases=parameters.loads.cut_loads;
assert(numel(sourceCases)==16,'FreshModel:Loads','Exactly 16 source CUT labels are required for this source case.');
cutVectors=zeros(16,7);
for k=1:16
    s=sourceCases(k);vec=[number(s,'fx_N'),number(s,'fy_N'),number(s,'fz_N'),number(s,'mx_Nm'),number(s,'my_Nm'),number(s,'mz_Nm')];
    assert(isfield(s,'already_factored')&&s.already_factored,'FreshModel:LoadConvention','This implementation requires explicitly already factored CUT resultants.');
    assert(strcmp(char(s.id),sprintf('CUT_ULS_%02d',k)),'FreshModel:LoadOrder','Source case labels must match their retained row order.');
    sf=number(s,'self_weight_factor');assert(sf>0,'FreshModel:Loads','Invalid self weight factor.');
    cutVectors(k,:)=[vec,sf];
    addCase(sprintf('CUT_ULS_%02d',k),[cut,vec],[0,0,-g*sf],{'lattice_leg','lattice_brace','lattice_crossbar','transition'});
end
massByGroup=struct();beamMass=0;beamGravityMass=0;bareLattice=0;
for k=1:numel(elements)
    e=elements(k);len=norm(nodes(e.n2,:)-nodes(e.n1,:));area=pi*(e.outer_diameter_m^2-(e.outer_diameter_m-2*e.thickness_m)^2)/4;
    amount=area*len*e.density_kg_m3*e.mass_factor;beamMass=beamMass+amount;
    beamGravityMass=beamGravityMass+area*len*e.density_kg_m3*e.gravity_mass_factor;
    if ~isfield(massByGroup,e.group),massByGroup.(e.group)=0;end
    massByGroup.(e.group)=massByGroup.(e.group)+amount;
    if startsWith(e.group,'lattice_'),bareLattice=bareLattice+amount/e.mass_factor;end
end
for k=1:numel(masses)
    group=masses(k).group;if ~isfield(massByGroup,group),massByGroup.(group)=0;end
    massByGroup.(group)=massByGroup.(group)+masses(k).mass_kg;
end
releases=nnz([elements.release_i_ry])+nnz([elements.release_j_ry]);
switch topology,case {'N','V'},np=12;nr=16;case 'X1',np=20;nr=16;case 'X2',np=24;nr=24;case 'X3',np=32;nr=24;case 'Lambda',np=20;nr=24;end
assert(releases==nr*ns,'Computation:ReleaseCount','Declared physical-end release count failed.');
assert(numel(members)==np*ns+numel(segments),'Computation:MemberCount','Unexpected physical member count.');
audit=struct('source',sourcePath,'generator','build_lattice','design_id',char(option(design,'id','unassigned')), ...
    'topology',topology,'panel_spacing',layout,'panel_count',ns,'bottom_diameter_m',db,'top_diameter_m',dt, ...
    'topology_scope','JCSR2024 prototype with 32 physical pieces per panel.', ...
    'shape_exponent',shape,'lattice_height_m',H,'panel_diameters_m',diameters,'panel_z_m',z,'crossing_z_m',crossZ,'face_checks',faceChecks, ...
    'brace_angle_range_deg',[min(memberAngles),max(memberAngles)],'node_count',size(nodes,1), ...
    'element_count',numel(elements),'physical_member_count',numel(members),'release_count',releases, ...
    'mass_factor',factor,'gravity_mass_factor',gravityFactor,'lattice_steel_mass_kg',bareLattice,'beam_dynamic_mass_kg',beamMass, ...
    'beam_gravity_mass_kg',beamGravityMass,'total_gravity_mass_kg',beamGravityMass+sum([masses.mass_kg]), ...
    'point_mass_kg',sum([masses.mass_kg]),'total_dynamic_mass_kg',beamMass+sum([masses.mass_kg]), ...
    'mass_by_group_kg',massByGroup,'unique_cut_vector_count',size(unique(cutVectors,'rows'),1), ...
    'connection_contract','X3 centre shared and continuous; column ends release only local y rotation', ...
    'local_axes_contract','Local x follows physical member I to J; brace/crossbar local z is outward face normal', ...
    'input_assumptions',{option(parameters,'assumptions',struct())},'node_groups',{nodeGroups}, ...
    'source_catalog',option(parameters,'source_catalog',struct()), ...
    'cut_load_factor_contract','A2 signed six resultants already contain SF; apply them directly. Only lower gravity receives each row SF.', ...
    'mass_factor_evidence','The source supports 1.15 in modal analysis for connection mass; it does not establish the gravity convention', ...
    'gravity_mass_assumption','Default 1.0 applies nominal member self weight; missing connection gravity is not proven negligible; 1.15 is an explicit sensitivity case', ...
    'design_options',design,'probe_force_N',probeF,'probe_torque_Nm',probeT, ...
    'interpretation','Lattice geometry and boundary conditions follow the specified design parameters.');
if strcmp(topology,'N')
 audit.topology_scope='N-derived cyclic face diagonals and panel-top rings with 12 physical members per panel.';
 audit.connection_contract='Continuous legs; two ry releases per diagonal/horizontal physical member at column nodes; no X-centre. Ring at every panel top counted once, including lattice top.';
 audit.N_face_diagonal_orientation='For each side c=1..4: lower c to upper mod(c,4)+1; cyclic orientation is a registered design choice.';
end
audit.generator='build_lattice';audit.topology_scope='Four-sided bracing graph with prescribed connectivity.';
audit.connection_contract='Finite rotational springs at designated brace and ring ends with continuous X intersections and Lambda ring apexes.';
model=struct('nodes',nodes,'elements',elements,'fixed_nodes',reshape(levelNodes(1,:),[],1), ...
    'rigid_links',links,'point_masses',masses,'cases',cases, ...
    'key_nodes',struct('cut',cut,'hub',hub,'tube_top',tubeTop,'lattice_top',levelNodes(end,:)), ...
    'members',members,'n_modes',option(design,'n_modes',6),'metadata',audit);

    function id=newNode(xyz,group)
        xyz=reshape(xyz,1,3);validateattributes(xyz,{'numeric'},{'finite','real'});
        found=find(max(abs(nodes-xyz),[],2)<1e-10,1);
        if isempty(found),nodes(end+1,:)=xyz;nodeGroups{end+1,1}=group;id=size(nodes,1);else,id=found;end
    end
    function parent=addMember(ni,nj,dtPair,topDiameter,group,panel,groupID,normal,releaseI,releaseJ,massFactor)
        start=nodes(ni,:);finish=nodes(nj,:);delta=finish-start;lengthM=norm(delta);
        assert(lengthM>1e-9,'FreshModel:ZeroLength','Zero length member.');ex=delta/lengthM;
        if isempty(normal)
            candidate=[0,1,0];if abs(dot(candidate,ex))>.9,candidate=[1,0,0];end
            ey=candidate-dot(candidate,ex)*ex;ey=ey/norm(ey);
        else
            assert(abs(dot(normal,ex))<1e-10,'FreshModel:Axis','Member leaves its face plane.');
            ey=cross(normal,ex);ey=ey/norm(ey);
        end
        parent=numel(members)+1;count=ceil(lengthM/mesh);previous=ni;firstE=numel(elements)+1;
        for j=1:count
            if j==count,node=nj;else,node=newNode(start+(j/count)*delta,group);end
            diameter=dtPair(1)+(topDiameter-dtPair(1))*(j-.5)/count;
            gravFactor=1;if startsWith(group,'lattice_'),gravFactor=gravityFactor;end
            e=struct('n1',previous,'n2',node,'outer_diameter_m',diameter,'thickness_m',dtPair(2), ...
                'young_pa',E,'shear_pa',G,'density_kg_m3',rho,'mass_factor',massFactor,'gravity_mass_factor',gravFactor,'local_y',ey, ...
                'release_i_ry',logical(releaseI&&j==1),'release_j_ry',logical(releaseJ&&j==count), ...
                'parent_id',parent,'group',group,'panel',panel);
            if isempty(elements),elements=e;else,elements(end+1)=e;end            
            previous=node;
        end
        rec=struct('parent_id',parent,'n1',ni,'n2',nj,'group',group,'panel',panel,'section_group',groupID, ...
            'physical_length_m',lengthM,'element_ids',firstE:numel(elements),'bottom_diameter_m',dtPair(1), ...
            'top_diameter_m',topDiameter,'thickness_m',dtPair(2),'local_y',ey, ...
            'release_i_ry',logical(releaseI),'release_j_ry',logical(releaseJ));
        if isempty(members),members=rec;else,members(end+1)=rec;end            
    end
    function addLink(master,slave)
        if master~=slave,links(end+1)=struct('master',master,'slave',slave);end
    end
    function addMass(node,mass,inertia,group)
        masses(end+1)=struct('node',node,'mass_kg',mass,'inertia_kg_m2',reshape(inertia,1,3),'group',group);
    end
    function addCase(id,nodal,gravity,groups)
        cases(end+1)=struct('id',id,'nodal',nodal,'gravity_m_s2',gravity,'gravity_groups',{groups});
    end
end

function value=option(s,name,fallback)
if isfield(s,name),value=s.(name);else,value=fallback;end
end
function value=number(s,name)
assert(isfield(s,name)&&isnumeric(s.(name))&&isscalar(s.(name))&&isfinite(s.(name)), ...
    'FreshModel:MissingEvidence','Parameter %s must be a finite sourced value or an explicit resolved assumption.',name);
value=double(s.(name));
end
function value=vector(s,name,n)
assert(isfield(s,name)&&isnumeric(s.(name))&&numel(s.(name))==n&&all(isfinite(s.(name))), ...
    'FreshModel:MissingEvidence','Parameter %s must have %d finite values.',name,n);
value=reshape(s.(name),1,n);
end
function dt=sectionPair(s)
dt=[number(s,'outer_diameter_m'),number(s,'thickness_m')];assertSections(dt);
end
function assertSections(dt)
assert(size(dt,2)==2&&all(isfinite(dt),'all')&&all(dt>0,'all')&&all(2*dt(:,2)<dt(:,1))&&all(dt(:,1)<20), ...
    'FreshModel:Sections','Sections must be physically valid [D,t] values in metres.');
end
function out=designSections(s,name,fallback,n)
out=option(s,name,fallback);if isvector(out)&&numel(out)==2,out=reshape(out,1,2);end
assertSections(out);if size(out,1)==1,out=repmat(out,n,1);end
assert(size(out,1)==n,'FreshModel:Sections','Section group %s needs one or panel_count rows.',name);
end
function out=sourceLegSections(lat,z,H)
source=lat.leg_sections_by_panel;assert(~isempty(source),'FreshModel:Sections','No source leg sections.');
middle=(z(1:end-1)+z(2:end))/2;out=zeros(numel(middle),2);
for k=1:numel(middle)
    index=min(numel(source),floor(middle(k)/H*numel(source))+1);
    out(k,:)=sectionPair(source(index));
end
end
function validateRigidGraph(links,n)
parent=zeros(n,1);
for k=1:numel(links)
    a=links(k).master;b=links(k).slave;
    assert(parent(b)==0||parent(b)==a,'FreshModel:RigidGraph','A rigid slave has two masters.');parent(b)=a;
end
for start=find(parent)'
    visited=false(n,1);j=start;
    while parent(j)>0
        assert(~visited(j),'FreshModel:RigidCycle','Rigid link graph contains a cycle.');visited(j)=true;j=parent(j);
    end
end
end
