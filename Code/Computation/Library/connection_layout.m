function layout=connection_layout(model,options,catalog)
                                                                         
                                                                              
arguments
 model struct
 options struct
 catalog struct
end
assert(isfield(options,'flange_bolt_count')&&isfield(options,'gusset_set'));
ms=model.members(:)';leg=find(strcmp({ms.group},'lattice_leg'),1);D=ms(leg).bottom_diameter_m;
N=model.metadata.panel_count;layout=plate_mass(D,options.flange_bolt_count,string(options.gusset_set),N,options,catalog);
z=model.metadata.panel_z_m(:);fl=zeros(0,6);gu=zeros(0,9);cn=[];
for m=ms,if strcmp(m.group,'lattice_leg'),cn=[cn,m.n1,m.n2];end,end            
cn=unique(cn);g=layout.Gussets;
for im=1:numel(ms)
 m=ms(im);group=string(m.group);
 if group=="lattice_leg"
  if any(abs(model.nodes(m.n2,3)-z(2:end-1))<1e-9)
   ie=m.element_ids(end);assert(model.elements(ie).n2==m.n2);
   fl=[fl;ie,2,m.n2,m.parent_id,m.panel,m.thickness_m];            
  end
 elseif ismember(group,["lattice_brace","lattice_crossbar"])
  gi=find(string({g.member_group})==group);assert(isscalar(gi));
  for en=1:2
   node=m.n1;ie=m.element_ids(1);if en==2,node=m.n2;ie=m.element_ids(end);end
   flag=m.release_i_ry;if en==2,flag=m.release_j_ry;end
   if flag
    ex=(model.nodes(m.n2,:)-model.nodes(m.n1,:))/m.physical_length_m;
    xyz=model.nodes(node,:)+(3-2*en)*g(gi).offset_m*ex;
    gu=[gu;ie,en,node,m.parent_id,m.panel,gi,xyz];            
   end
  end
 end
end
F=array2table(fl,'VariableNames',{'Element','End','Node','Parent','Panel','ColumnThickness_m'});
G=array2table(gu,'VariableNames',{'Element','End','Node','Parent','Panel','CatalogIndex','CentroidX_m','CentroidY_m','CentroidZ_m'});
                                                                        
layout.FlangePairCount=height(F);
layout.DTJCount=sum(G.CatalogIndex==find(string({g.member_group})=="lattice_brace"));
layout.CTJCount=sum(G.CatalogIndex==find(string({g.member_group})=="lattice_crossbar"));
layout.DefinedPlateMass_kg=layout.FlangePairCount*layout.FlangePairPlateMass_kg+layout.DTJCount*layout.DTJPlateMass_kg+layout.CTJCount*layout.CTJPlateMass_kg;
layout.CountScope='Counts recovered from declared finite member ends, including Lambda apex. Original plate catalog assumed per end; no center interaction, interference, weld or local qualification.';
assert(height(F)==layout.FlangePairCount);assert(sum(G.CatalogIndex==find(string({g.member_group})=="lattice_brace"))==layout.DTJCount);
assert(height(G)==layout.DTJCount+layout.CTJCount);
F.PlateMass_kg=repmat(layout.FlangePairPlateMass_kg,height(F),1);
G.PlateMass_kg=arrayfun(@(i)g(i).plate_package_mass_kg,G.CatalogIndex);
nodes=[F.Node;G.Node];mass=[F.PlateMass_kg;G.PlateMass_kg];[un,~,ic]=unique(nodes);
layout.MassNodes=table(un,accumarray(ic,mass),'VariableNames',{'Node','mass_kg'});
layout.Flanges=F;layout.GussetConnections=G;
assert(abs(sum(layout.MassNodes.mass_kg)-layout.DefinedPlateMass_kg)<1e-8);
layout.MassPlacement='Specified plate packages lumped at existing physical connection nodes; centroids retained, rotary inertia and offset mass effects not included.';
layout.ModelResponseRead=false;
layout.GussetConnections.NodeKind=string(model.metadata.node_groups(layout.GussetConnections.Node));
layout.UnqualifiedCenterKinds=unique(string(model.metadata.node_groups(ismember(string(model.metadata.node_groups),["lattice_joint","lattice_apex"]))));
layout.CenterDetailQualification=false;
end
