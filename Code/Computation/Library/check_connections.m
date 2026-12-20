function out=check_connections(model,T,layout,c)
                                                                           
                                                                        
                                                                       
assert(istable(T));T.Case=string(T.Case);T=T((contains(T.Case,"CUT_ULS_")|startsWith(T.Case,"HUBSRC_")),:);assert(~isempty(T));
assert(isfield(c,'gussets'));f=layout.Flange;g=layout.Gussets;fl=cell(height(layout.Flanges),1);gu=cell(height(layout.GussetConnections),1);
for i=1:height(layout.Flanges)
 a=layout.Flanges(i,:);U=T(T.Element==a.Element&T.End==a.End,:);assert(~isempty(U));
 D=model.elements(a.Element).outer_diameter_m*1000;n=layout.FlangeBoltCount;rb=D/2+f.b_mm;N=U.Fx_N;M=hypot(U.My_Nm,U.Mz_Nm)*1000;
 K=max(f.prying_floor,f.prying_m*(f.a_mm+f.b_mm)/f.a_mm);
 nb=max(0,N/n+2*f.prying_m*M/(n*D)*(f.a_mm+f.b_mm)/f.a_mm);
 nr=max(0,N/n+2*M/(n*rb));bt=K*max(nb,nr);
 bv=hypot(U.Fy_N,U.Fz_N)/n+abs(U.Mx_Nm)*1000/(n*rb);
 eta=bt/(.8*f.preload_N)+bv/(.9*f.friction_planes*f.friction_coefficient*f.preload_N);
 rf=max(nb,nr)*f.b_mm/f.a_mm;pitch=2*rb*sin(pi/n);[fs,fv]=strength(f.plate_t_mm,c);
 bend=5*rf*(f.a_mm/2)/(pitch*f.plate_t_mm^2)/fs;
 shear=1.5*rf/(f.plate_t_mm*pitch)/fv;
 fl{i}=table(U.Case,repmat(a.Element,height(U),1),repmat(a.Parent,height(U),1),repmat(a.Node,height(U),1),eta,bend,shear,bt,bv,...
  'VariableNames',{'Case','Element','Parent','Node','BoltInteraction','PlateBending','PlateShear','BoltTension_N','BoltShear_N'});
end
for i=1:height(layout.GussetConnections)
 a=layout.GussetConnections(i,:);q=g(a.CatalogIndex);U=T(T.Element==a.Element&T.End==a.End,:);assert(~isempty(U));
 [xx,yy]=ndgrid(((0:q.nx-1)-(q.nx-1)/2)*q.pitch_x_mm,((0:q.ny-1)-(q.ny-1)/2)*q.pitch_y_mm);x=xx(:)';y=yy(:)';rr=sum(x.^2+y.^2);
 F=-[U.Fx_N,U.Fy_N,U.Fz_N];M=-[U.Mx_Nm,U.My_Nm,U.Mz_Nm];
 r=repmat([(3-2*a.End)*q.offset_m,0,0],height(U),1);M=M-cross(r,F,2);M=M*1000;
 vx=F(:,1)/q.n-M(:,3)*y/rr;vy=F(:,2)/q.n+M(:,3)*x/rr;bv=hypot(vx,vy);
 bt=abs(F(:,3)/q.n+M(:,1)*y/sum(y.^2)-M(:,2)*x/sum(x.^2));
 eta=max(bv/(.9*c.gusset_friction_planes*c.gusset_friction_coefficient*q.preload_N)+bt/(.8*q.preload_N),[],2);
 wn=q.width_mm-q.ny*max(q.bolt_d_mm+4,q.hole_d_mm);assert(wn>0);
 [fc,~]=strength(q.central_t_mm,c);[fa,~]=strength(q.cover_t_mm,c);
 sc=abs(F(:,1))/(wn*q.central_t_mm)+abs(M(:,3))/(q.central_t_mm*wn^2/6)+abs(M(:,2))/(wn*q.central_t_mm^2/6);
 sa=abs(F(:,1))/(2*wn*q.cover_t_mm)+abs(M(:,3))/(2*q.cover_t_mm*wn^2/6)+abs(M(:,2))/(2*wn*q.cover_t_mm^2/6);
 gu{i}=table(U.Case,repmat(a.Element,height(U),1),repmat(a.Parent,height(U),1),repmat(a.Node,height(U),1),repmat(string(q.id),height(U),1),eta,sc/fc,sa/fa,...
  'VariableNames',{'Case','Element','Parent','Node','Detail','BoltInteraction','CentralPlate','CoverPlates'});
end
F=vertcat(fl{:});G=vertcat(gu{:});ratios=[max(F.BoltInteraction),max(F.PlateBending),max(F.PlateShear),max(G.BoltInteraction),max(G.CentralPlate),max(G.CoverPlates)];
names=["FlangeBolt","FlangePlateBending","FlangePlateShear","GussetBolt","GussetCentralPlate","GussetCoverPlates"];
control=cell(6,1);tabs={F,F,F,G,G,G};fields={'BoltInteraction','PlateBending','PlateShear','BoltInteraction','CentralPlate','CoverPlates'};
for i=1:6
 tab=tabs{i};[v,j]=max(tab.(fields{i}));control{i}=table(names(i),v,tab.Case(j),tab.Element(j),tab.Parent(j),tab.Node(j),...
 'VariableNames',{'Metric','Value','ControlCase','Element','Parent','Node'});
end
out=struct('Ratios',ratios,'RatioNames',names,'GeometryRatios',layout.GeometryRatios,...
 'FiniteScreenPass',layout.GeometryPass&&all(ratios<=1),'FlangeCases',F,'GussetCases',G,'Controls',vertcat(control{:}),...
 'FullJointQualified',false,'OpenItems',{c.open_items},'Scope','Finite equilibrium/source-formula screens; no contact, local tube, block shear, plate buckling, weld or fatigue qualification.');
end
function [f,fv]=strength(t,c)
q=c.q355_design_strength_table;i=find(t<=q.upper_thickness_mm,1);assert(~isempty(i)&&t>0,'Computation:Detail','Thickness outside verified material table.');f=q.f_MPa(i);fv=q.fv_MPa(i);
end
