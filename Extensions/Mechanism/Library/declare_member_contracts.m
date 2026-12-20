function model=declare_member_contracts(model)
                                                                          
ms=model.members;xyz=model.nodes;topo=string(model.metadata.topology);
for i=1:numel(ms)
 m=ms(i);L=m.physical_length_m;kind="actual_unsplit_member";
 split=(topo=="X3"&&string(m.group)=="lattice_leg")||...
  (ismember(topo,["X1","X2","X3"])&&string(m.group)=="lattice_brace")||...
  (ismember(topo,["X3","Lambda"])&&string(m.group)=="lattice_crossbar");
 if split
  candidates=find(strcmp({ms.group},m.group)&[ms.panel]==m.panel);partners=[];
  for j=candidates
   if j==i,continue;end
   n=ms(j);shared=intersect([m.n1,m.n2],[n.n1,n.n2]);if numel(shared)~=1,continue;end
   a=setdiff([m.n1,m.n2],shared);b=setdiff([n.n1,n.n2],shared);
   u=xyz(a,:)-xyz(shared,:);v=xyz(b,:)-xyz(shared,:);
   if abs(dot(u,v)/(norm(u)*norm(v))+1)<1e-10,partners(end+1)=j;end            
  end
  assert(numel(partners)==1,'Computation:ConstructionSpan','Each split piece must have exactly one collinear companion.');
  L=L+ms(partners).physical_length_m;kind="full_collinear_pair_without_assumed_center_restraint";
 end
 model.members(i).construction_span_m=L;model.members(i).construction_span_basis=char(kind);
end
model.metadata.construction_span_contract='Actual complete construction member or collinear pair recovered from graph, independent of FE subdivisions. No effective-length/local-center-restraint certification.';
model.metadata.derived_graph_protocol='six_declared_connection_graphs';
end
