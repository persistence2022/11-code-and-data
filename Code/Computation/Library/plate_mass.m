function s=plate_mass(D_m,n,gusset_set,N,options,c)
                                                                          
                                                                         
                                                                                
arguments
 D_m (1,1) double {mustBePositive}
 n (1,1) double {mustBeInteger,mustBePositive}
 gusset_set (1,1) string
 N (1,1) double {mustBeInteger,mustBePositive}=8
 options struct=struct()
 c struct=struct()
end
assert(isfield(c,'gussets'));f=c.flange;
for name=["b_mm","a_mm","plate_t_mm"]
 if isfield(options,name),f.(name)=options.(name);end
end
assert(mod(n,4)==0,'Computation:Detail','Bolt count must preserve fourfold symmetry.');
key="set_"+erase(gusset_set,"set_");assert(isfield(c.gusset_sets,key),'Computation:Detail','Unknown gusset set.');
ids=string(c.gusset_sets.(key));gg=c.gussets;pick=ismember(string({gg.id}),ids);g=gg(pick);
assert(numel(g)==2);D=D_m*1000;rb=D/2+f.b_mm;OD=2*(rb+f.a_mm);
chord=2*rb*sin(pi/n);nmax=floor(pi/asin(3*f.hole_d_mm/(2*rb)));
pair=c.steel_density_kg_m3*1e-9*2*(pi*((OD/2)^2-(D/2)^2)-n*pi*f.hole_d_mm^2/4)*f.plate_t_mm;
assert(pair>0);
fr=[3*f.hole_d_mm/chord,2*f.hole_d_mm/f.a_mm,1.5*f.hole_d_mm/f.b_mm,...
 f.a_mm/min(4*f.hole_d_mm,8*f.plate_t_mm),chord/min(8*f.hole_d_mm,12*f.plate_t_mm)];
gr=[];gm=zeros(1,2);
for i=1:2
 q=g(i);nn=q.nx*q.ny;W=(q.ny-1)*q.pitch_y_mm+2*q.edge_y_mm;L=(q.nx-1)*q.pitch_x_mm+2*q.edge_x_mm;
 area=W*L-nn*pi*q.hole_d_mm^2/4;gm(i)=c.steel_density_kg_m3*1e-9*area*(q.central_t_mm+2*q.cover_t_mm);
 g(i).n=nn;g(i).width_mm=W;g(i).length_mm=L;g(i).plate_package_mass_kg=gm(i);
 t=min(q.central_t_mm,q.cover_t_mm);
 gr(i,:)=[3*q.hole_d_mm/min(q.pitch_x_mm,q.pitch_y_mm),2*q.hole_d_mm/q.edge_x_mm,...
  1.5*q.hole_d_mm/q.edge_y_mm,max(q.pitch_x_mm,q.pitch_y_mm)/min(8*q.hole_d_mm,12*t),...
  max(q.edge_x_mm,q.edge_y_mm)/min(4*q.hole_d_mm,8*t)];            
end
di=find(string({g.member_group})=="lattice_brace");hi=find(string({g.member_group})=="lattice_crossbar");
nf=4*(N-1);nd=16*N;nh=8*N;
s=struct('Revision',c.revision,'ColumnDiameter_m',D_m,'PanelCount',N,'FlangeBoltCount',n,...
 'Flange',f,'Gussets',g,'GussetSet',gusset_set,'BoltCircle_mm',2*rb,'FlangeOutsideDiameter_mm',OD,...
 'ChordPitch_mm',chord,'MaxCountBySpacing',nmax,'MaxFourfoldCountBySpacing',4*floor(nmax/4),...
 'FlangePairPlateMass_kg',pair,'DTJPlateMass_kg',gm(di),'CTJPlateMass_kg',gm(hi),...
 'FlangePairCount',nf,'DTJCount',nd,'CTJCount',nh,'DefinedPlateMass_kg',nf*pair+nd*gm(di)+nh*gm(hi),...
 'GeometryRatios',[fr,gr(1,:),gr(2,:)],'GeometryPass',all([fr,gr(:)']<=1+1e-12),...
 'FlangeGeometryRatios',fr,'GussetGeometryRatios',gr,...
 'OpenItems',{c.open_items},'MassScope',c.mass_scope,'FullJointQualified',false);
end
