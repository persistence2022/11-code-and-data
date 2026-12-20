function [model,ledger]=hub_load_model(base,src,sf)
model=base;cut=model.key_nodes.cut;top=model.key_nodes.tube_top;assert(abs(model.nodes(top,3)-177.5)<1e-8);
ids=string({base.cases.id});templates=cell(2,1);for j=1:2,angle=45*(j-1);templates{j}=base.cases(find(ids==sprintf('CUT_ULS_01_A%03d_WP',angle),1));end
cases=struct([]);rows={};keys=strings(0,1);uniqueNo=0;
for j=1:height(src)
 force=[src.Fx_N(j),src.Fy_N(j),src.Fz_N(j)];moment=[src.Mx_Nm(j),src.My_Nm(j),src.Mz_Nm(j)];
 for a=1:2
  angle=45*(a-1);R=[cosd(angle),-sind(angle),0;sind(angle),cosd(angle),0;0,0,1];six=[(R*force')',(R*moment')'];c=templates{a};
                                                                                     
  c.nodal=c.nodal(c.nodal(:,1)~=cut,:);c.nodal=[top,six;c.nodal];c.gravity_m_s2=[0,0,-9.81*sf];
  c.gravity_groups={'lattice_leg','lattice_brace','lattice_crossbar','lattice_connection','transition','tube'};
  assert(~any(strcmp(c.gravity_groups,'equipment')));label=sprintf('HUBSRC_%02d_A%03d_G%03d',j,angle,round(100*sf));
  identity=struct('nodal',c.nodal,'gravity',c.gravity_m_s2,'groups',{c.gravity_groups},'distributed',c.element_loads_global_N_m);key=string(hashtext(jsonencode(identity)));
  existing=find(keys==key,1);if isempty(existing),uniqueNo=uniqueNo+1;existing=uniqueNo;keys(existing)=key;c.id=label;cases=[cases,c];end            
  app=appliedResultant(model,c,cut);
  rows{end+1}=struct('SourceEvent',j,'SourceRow',src.source_row(j),'ExtremeComponent',src.extreme_component(j),'Extreme',src.extreme(j),'DLC',src.DLC(j),...
   'Azimuth_deg',angle,'SourceLabel',label,'UniqueCase',cases(existing).id,'GravityParameter',sf,'SourceSixVectorAt177p5',six,...
   'TotalAppliedResultantAboutCut',app,'InputForcePreservationError',max(abs(c.nodal(1,2:7)-six)));            
 end
end
model.cases=cases;ledger=rows;model.metadata.m26_hub_scope='Actual source177.5m six-vectors; no duplicated RNA gravity; upper distributed aerodynamics not reconstructed.';
end

function total=appliedResultant(model,c,cut)
origin=model.nodes(cut,:);F=zeros(1,3);M=zeros(1,3);
for j=1:size(c.nodal,1),q=c.nodal(j,:);f=q(2:4);F=F+f;M=M+q(5:7)+cross(model.nodes(q(1),:)-origin,f);end
for j=1:numel(model.elements)
 e=model.elements(j);mid=(model.nodes(e.n1,:)+model.nodes(e.n2,:))/2;L=norm(model.nodes(e.n2,:)-model.nodes(e.n1,:));f=zeros(1,3);
 if ismember(e.group,c.gravity_groups),D=e.outer_diameter_m;t=e.thickness_m;m=pi*(D^2-(D-2*t)^2)/4*L*e.density_kg_m3*e.gravity_mass_factor;f=f+m*c.gravity_m_s2;end
 ix=find(c.element_loads_global_N_m(:,1)==j);if ~isempty(ix),f=f+sum(c.element_loads_global_N_m(ix,2:4),1)*L;end
 F=F+f;M=M+cross(mid-origin,f);
end
for p=model.point_masses,if ismember(p.group,c.gravity_groups),f=p.mass_kg*c.gravity_m_s2;F=F+f;M=M+cross(model.nodes(p.node,:)-origin,f);end,end
total=[F M];
end

function h=hashtext(s)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(unicode2native(char(s),'UTF-8'));h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
