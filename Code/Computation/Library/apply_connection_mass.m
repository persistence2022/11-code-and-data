function [model,ledger]=apply_connection_mass(model,layout,options)
                                                                          
                                                                        
if nargin<3,options=struct();end
if ~isfield(options,'mode'),options.mode='explicit';end
if ~isfield(options,'residual_fraction'),options.residual_fraction=0;end
mode=string(options.mode);res=options.residual_fraction;
assert(isscalar(res)&&isfinite(res)&&res>=0&&res<=.2);
assert(ismember(mode,["explicit","uniform_same_total","legacy15_inertia"]));
assert(~isfield(model.metadata,'r5_connection_mass'),'Computation:DoubleMass','A connection mass scheme has already been applied.');
ne=numel(model.elements);bare=zeros(ne,1);lower=startsWith(string({model.elements.group}),'lattice_');
upper=struct();upper.elements=model.elements(~lower);upper.point_masses=model.point_masses;upper.rigid_links=model.rigid_links;
for i=find(lower)
 e=model.elements(i);L=norm(model.nodes(e.n2,:)-model.nodes(e.n1,:));D=e.outer_diameter_m;t=e.thickness_m;
 bare(i)=pi/4*(D^2-(D-2*t)^2)*L*e.density_kg_m3;
 model.elements(i).mass_factor=1;model.elements(i).gravity_mass_factor=1;
end
steel=sum(bare);defined=layout.DefinedPlateMass_kg;residual=steel*res;
assert(abs(sum(layout.MassNodes.mass_kg)-defined)<1e-7);
explicit=0;factor=1;gravFactor=1;
switch mode
 case 'explicit'
  explicit=defined;factor=1+res;gravFactor=1+res;
  for j=1:height(layout.MassNodes)
   n=layout.MassNodes.Node(j);assert(n>=1&&n<=size(model.nodes,1));
   model.point_masses(end+1)=struct('node',n,'mass_kg',layout.MassNodes.mass_kg(j),...
    'inertia_kg_m2',[0 0 0],'group','lattice_connection');
  end
 case 'uniform_same_total'
  factor=1+(defined+residual)/steel;gravFactor=factor;
 case 'legacy15_inertia'
  assert(res==0,'Computation:MassScenario','Legacy15 mode excludes additional residual mass.');factor=1.15;gravFactor=1;
end
for i=find(lower),model.elements(i).mass_factor=factor;model.elements(i).gravity_mass_factor=gravFactor;end
for j=1:numel(model.cases)
 groups=string(model.cases(j).gravity_groups);
 if any(startsWith(groups,'lattice_'))&&~any(groups=="lattice_connection")
  model.cases(j).gravity_groups=[reshape(cellstr(groups),1,[]),{'lattice_connection'}];
 end
end
assert(isequal(upper.elements,model.elements(~lower))&&isequal(upper.point_masses,model.point_masses(1:numel(upper.point_masses)))&&isequal(upper.rigid_links,model.rigid_links));
nodes=layout.MassNodes;nodes.x_m=model.nodes(nodes.Node,1);nodes.y_m=model.nodes(nodes.Node,2);nodes.z_m=model.nodes(nodes.Node,3);
ledger=struct('Mode',char(mode),'BareLatticeMass_kg',steel,'DefinedPlateMass_kg',defined,...
 'SpecifiedComponentObjective_kg',steel+defined,'ResidualAssumedMass_kg',residual,'ResidualFraction',res,...
 'ActualExplicitPointMass_kg',explicit,'LatticeDynamicMass_kg',steel*factor+explicit,...
 'LatticeGravityMass_kg',steel*gravFactor+explicit,'BeamModalFactor',factor,'BeamGravityFactor',gravFactor,...
 'MassNodes',nodes,'OpenItems',{layout.OpenItems},'BoltAssemblyMassStatus','NOT_QUANTIFIED',...
 'LocationApproximation','Specified plate packages at true physical nodes; zero added rotary inertia; recorded centroid offsets not represented by the primary nodal mass scheme.',...
 'MassScope','Members plus specified plate components only; no full BOM or installed-mass claim.');
model.metadata.analysis_revision='specified_plate_inventory';model.metadata.mass_factor=factor;model.metadata.gravity_mass_factor=gravFactor;
model.metadata.mass_factor_evidence='Explicit specified plate ledger replaces source15percent allowance; residual values are separately declared assumptions.';
model.metadata.gravity_mass_assumption='Specified plate gravity included at corresponding lower nodes; source A2 upper contributions are not duplicated.';
model.metadata.r5_connection_mass=rmfield(ledger,'MassNodes');
dynamic=0;gravity=0;byGroup=struct();
for i=1:ne
 e=model.elements(i);L=norm(model.nodes(e.n2,:)-model.nodes(e.n1,:));D=e.outer_diameter_m;t=e.thickness_m;
 m=pi/4*(D^2-(D-2*t)^2)*L*e.density_kg_m3;
 dynamic=dynamic+m*e.mass_factor;gravity=gravity+m*e.gravity_mass_factor;
 if ~isfield(byGroup,e.group),byGroup.(e.group)=0;end;byGroup.(e.group)=byGroup.(e.group)+m*e.mass_factor;
end
point=sum([model.point_masses.mass_kg]);
for p=model.point_masses
 if ~isfield(byGroup,p.group),byGroup.(p.group)=0;end;byGroup.(p.group)=byGroup.(p.group)+p.mass_kg;
end
model.metadata.lattice_steel_mass_kg=steel;model.metadata.beam_dynamic_mass_kg=dynamic;
model.metadata.beam_gravity_mass_kg=gravity;model.metadata.point_mass_kg=point;
model.metadata.total_dynamic_mass_kg=dynamic+point;model.metadata.total_gravity_mass_kg=gravity+point;
model.metadata.mass_by_group_kg=byGroup;
end
