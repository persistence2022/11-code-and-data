function audit=validate_graph(model,layout,upperCheck)
                                                                             
nn=size(model.nodes,1);edges=[[model.elements.n1]',[model.elements.n2]'];
edges=[edges;[model.rigid_links.master]',[model.rigid_links.slave]'];
g=graph(edges(:,1),edges(:,2),[],nn);component=conncomp(g);
assert(max(component)==1,'Computation:Connectivity','Disconnected physical graph');
assert(numel(model.fixed_nodes)==4&&all(model.nodes(model.fixed_nodes,3)==0));
assert(all(upperCheck.Passed)&&all([model.members.construction_span_m]>0));
mass=0;maxLengthError=0;minClear=Inf;
for m=model.members
 es=model.elements(m.element_ids);len=arrayfun(@(e)norm(model.nodes(e.n2,:)-model.nodes(e.n1,:)),es);
 maxLengthError=max(maxLengthError,abs(sum(len)-m.physical_length_m));
 assert(numel(unique([es.parent_id]))==1&&es(1).parent_id==m.parent_id);
 assert(es(1).n1==m.n1&&es(end).n2==m.n2);
 assert(m.construction_span_m>=m.physical_length_m*(1-1e-12));
 for e=es
  assert(e.outer_diameter_m>2*e.thickness_m&&e.thickness_m>0&&e.young_pa>0&&e.density_kg_m3>0);
  if startsWith(e.group,'lattice_')
   q=q355_material(e.thickness_m);assert(q.f_Pa>0);
   A=pi*(e.outer_diameter_m^2-(e.outer_diameter_m-2*e.thickness_m)^2)/4;
   mass=mass+A*norm(model.nodes(e.n2,:)-model.nodes(e.n1,:))*e.density_kg_m3;
  end
  minClear=min(minClear,e.outer_diameter_m-2*e.thickness_m);
 end
end
expected=sum(arrayfun(@(m)double(m.release_i_ry)+double(m.release_j_ry),model.members));
assert(expected==height(layout.GussetConnections),'Computation:JointInventory','A declared finite physical end lacks a plate-package record');
assert(all(ismember(string(layout.GussetConnections.NodeKind),["lattice_leg","lattice_apex"])));
physicalNodes=unique([[model.members.n1],[model.members.n2]]);nodeKinds=string(model.metadata.node_groups);
centers=physicalNodes(ismember(nodeKinds(physicalNodes),["lattice_joint","lattice_apex"]));
for node=centers
 members=model.members([model.members.n1]==node|[model.members.n2]==node);
 degree=4;if string(model.metadata.topology)=="X3",degree=6;end
 assert(numel(members)==degree,'Computation:CenterDegree','Unexpected physical center degree');
 if nodeKinds(node)=="lattice_joint"
  for m=members,flag=m.release_i_ry;if m.n2==node,flag=m.release_j_ry;end;assert(~flag);end
 end
end
isApex=layout.GussetConnections.NodeKind=="lattice_apex";
if string(model.metadata.topology)=="Lambda",assert(sum(isApex)==8*model.metadata.panel_count);else,assert(~any(isApex));end
rel=abs(mass-model.metadata.lattice_steel_mass_kg)/mass;assert(rel<1e-10&&maxLengthError<1e-9);
audit=struct('ConnectedComponents',max(component),'MaterialPass',true,'PhysicalSpanPass',true,'UpperModulePass',all(upperCheck.Passed),...
 'MassRelativeError',rel,'MaxMemberElementLengthClosure_m',maxLengthError,'MinimumInnerDiameter_m',minClear,...
 'PhysicalMemberCount',numel(model.members),'ElementCount',numel(model.elements),'NodeCount',nn,...
 'FlangeCount',height(layout.Flanges),'FiniteEndCount',height(layout.GussetConnections),'ApexBraceEndCount',sum(isApex),...
 'CenterKinds',{layout.UnqualifiedCenterKinds},'CenterDetailsQualified',false,'Pass',true);
end
