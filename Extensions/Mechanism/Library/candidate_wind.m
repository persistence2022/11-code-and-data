function [wind,audit] = candidate_wind(model,o)
                                                               
                                                                  
                                                                              
xyz=model.nodes;es=model.elements;ms=model.members;zlev=model.metadata.panel_z_m(:);
np=numel(zlev)-1;na=numel(o.angles_deg);H=xyz(model.key_nodes.hub,3);
assert(H>0&&H<=350&&np==fix(np)&&np>=5&&np<=10,'Computation:WindPanelDomain','Registered integer panel count is5..10');
assert(abs(zlev(end)-81.9)<1e-8,'Computation:WindDomain','Only the fixed81.9m lattice is registered.');
widths=zeros(np+1,1);
for j=1:numel(zlev)
  ids=find(abs(xyz(:,3)-zlev(j))<1e-7);
  widths(j)=max(xyz(ids,1))-min(xyz(ids,1));
end
assert(min(widths)>0);bottomCirc=widths(1)*sqrt(2);
assert(bottomCirc>=17-1e-6&&bottomCirc<=31+1e-6);
assert(abs(widths(end)*sqrt(2)-17)<1e-6);
f=o.fundamental_frequency_hz;
assert(isfinite(f)&&f>0,'Computation:WindFrequency','Provide candidate fundamental_frequency_hz.');
x1=30*f/sqrt(o.roughness_kw*o.basic_pressure_kPa);
assert(x1>5,'Computation:WindFormulaDomain','GB50009 8.4.4 requires x1>5.');
R=sqrt(pi/(6*o.damping_ratio)*x1^2/(1+x1^2)^(4/3));
rhoZ=10*sqrt(H+60*exp(-H/60)-60)/H;
ratioTop=widths(end)/widths(1);
thetaV=interp1([.1,.2,.3,.4,.5,.6,.7,.8,.9,1],[5.60,3.30,2.53,2.08,1.75,1.50,1.32,1.20,1.10,1],max(.1,min(1,ratioTop)));
panelRows=cell(np*na,1);pos=0;
wind=repmat(struct('angle_deg',0,'element_loads_global_N_m',zeros(0,4),'nodal',zeros(0,7),'force_N',zeros(1,3),'moment_Nm',zeros(1,3)),na,1);
for ia=1:na
  angle=o.angles_deg(ia);d=[cosd(angle),sind(angle),0];lateral=[-d(2),d(1),0];
  [phi,modeInfo]=directionalPhi(model,o,d,zlev(2:end));
  B=max(widths)*(abs(d(1))+abs(d(2)));
  assert(B<=2*H);
  rhoX=10*sqrt(B+50*exp(-B/50)-50)/B;
  qrows=zeros(0,4);totalF=zeros(1,3);totalM=zeros(1,3);
  for j=1:np
    mids=find([ms.panel]==j & startsWith(string({ms.group}),'lattice_'));
    assert(~isempty(mids));shape=polyshape;
    for im=reshape(mids,1,[])
      member=ms(im);a=xyz(member.n1,:);b=xyz(member.n2,:);
      uv=[dot(a,lateral),a(3);dot(b,lateral),b(3)];v=diff(uv);Lproj=norm(v);
      if Lproj<1e-10,continue;end
      normal=[-v(2),v(1)]/Lproj;D=member.bottom_diameter_m;
      if isfield(member,'top_diameter_m'),assert(abs(D-member.top_diameter_m)<1e-10,'Computation:WindMember','Lattice members must have a uniform diameter.');end
      points=[uv(1,:)+D/2*normal;uv(2,:)+D/2*normal;uv(2,:)-D/2*normal;uv(1,:)-D/2*normal];
      part=polyshape(points(:,1),points(:,2),'Simplify',false);
      shape=union(shape,part);
    end
                                                                        
                                                                            
    bound=max(abs(xyz(:)))+100;
    strip=polyshape([-bound,bound,bound,-bound],[zlev(j),zlev(j),zlev(j+1),zlev(j+1)]);
    shape=intersect(shape,strip);An=area(shape);
    gross=.5*(widths(j)+widths(j+1))*(abs(d(1))+abs(d(2)))*(zlev(j+1)-zlev(j));
    solidity=An/gross;
    assert(solidity>0&&solidity<=.5,'Computation:Solidity','Projected solidity must lie in(0,.5] for registered coefficient table.');
    phiTable=[.1,.2,.3,.4,.5];
    if angle==0,coeff=[2.6,2.4,2.2,2.0,1.9];else,coeff=[2.9,2.7,2.4,2.2,1.9];end
    muAngle=interp1(phiTable,coeff,max(.1,solidity));mu=muAngle*o.circular_multiplier;
    muZ=(max(10,zlev(j+1))/10)^.30;
    thetaB=widths(j+1)/widths(1);
    correction=max(1,thetaB*thetaV);
    Bz=.910*H^.218*rhoZ*rhoX*phi(j)/muZ*correction;
    betaRaw=1+2*2.5*.14*Bz*sqrt(1+R^2);
    beta=max(1,o.beta_scale*betaRaw);
    pressure=o.basic_pressure_kPa*1000*muZ*mu*beta*o.wind_pressure_scale;
    F=pressure*An;
    ids=find([es.panel]==j & startsWith(string({es.group}),'lattice_'));
    weights=zeros(numel(ids),1);lengths=weights;
    for k=1:numel(ids)
      e=es(ids(k));v=xyz(e.n2,:)-xyz(e.n1,:);lengths(k)=norm(v);
      weights(k)=e.outer_diameter_m*norm(cross(v,d));
    end
    denom=sum(weights);assert(denom>0);
    for k=1:numel(ids)
      e=es(ids(k));q=F*weights(k)/denom/lengths(k)*d;
      qrows(end+1,:)=[ids(k),q];            
      fEl=q*lengths(k);mid=(xyz(e.n1,:)+xyz(e.n2,:))/2;
      totalF=totalF+fEl;totalM=totalM+cross(mid,fEl);
    end
    pos=pos+1;
    panelRows{pos}={angle,j,zlev(j),zlev(j+1),An,gross,solidity,muZ,muAngle,o.circular_multiplier,mu,phi(j),f,R,rhoX,rhoZ,correction,Bz,betaRaw,beta,pressure,F,denom,string(modeInfo)};
  end
                                                                        
  tp=find(strcmp(string({model.point_masses.group}),'transition'),1);
  assert(~isempty(tp),'Computation:TPNode','A transition mass/reference node is required.');
  tpNode=model.point_masses(tp).node;ztp=xyz(tpNode,3);
  [phiTP,~]=directionalPhi(model,o,d,ztp);
  muZ=(87.5/10)^.3;Bz=.910*H^.218*rhoZ*rhoX*phiTP/muZ;
  betaRaw=1+2*2.5*.14*Bz*sqrt(1+R^2);beta=max(1,o.beta_scale*betaRaw);
  tpArea=o.transition_envelope_width_m*o.transition_height_m;
  tpForce=o.basic_pressure_kPa*1000*muZ*o.transition_shape_scenario*beta*tpArea*o.wind_pressure_scale*d;
  nodal=[tpNode,tpForce,0,0,0];totalF=totalF+tpForce;totalM=totalM+cross(xyz(tpNode,:),tpForce);
  wind(ia)=struct('angle_deg',angle,'element_loads_global_N_m',qrows,'nodal',nodal,'force_N',totalF,'moment_Nm',totalM);
end
names={'Angle_deg','Panel','Zbottom_m','Ztop_m','ProjectedUnionArea_m2','GrossProjectedArea_m2','Solidity','MuZ','AngularCoefficient','CircularMultiplier','MuS','ModePhi','FundamentalFrequency_Hz','ResonanceR','RhoX','RhoZ','TaperCorrection','BackgroundBz','BetaRaw','BetaUsed','CharacteristicPressure_Pa','CharacteristicForce_N','AllocationRawArea_m2','ModeProjection'};
audit=struct('Panels',cell2table(vertcat(panelRows{:}),'VariableNames',names),'source','GB50009-2012 original pages60,69,70; thesis215-218','projection','Union of projected physical-member rectangular silhouettes, clipped by panel; circular end caps and plate accessories excluded.',...
 'allocation','Total panel drag distributed over all lattice FE members proportional to D times projected member length. This is a global equivalent-static allocation, not measured local shielding pressure.',...
 'beta_scope','Whole-system first horizontal bending subspace; nonreducing lattice taper surrogate for hybrid tower. Not a certified stochastic aeroelastic calculation.',...
 'transition_scope','Fixed rectangular17m*5.6m projected envelope with assumedCd1.3. Parameter scenario; not an exact TP shape-specific code coefficient.',...
 'mode_frequency_Hz',f,'wind_signs',o.wind_signs,'beta_scale',o.beta_scale,'wind_pressure_scale',o.wind_pressure_scale);
end

function [phi,info]=directionalPhi(model,o,d,zquery)
assert(isfield(o,'preliminary_result'),'Computation:ModalInput','Provide preliminary_result including Modes and Frequencies.');
r=o.preliminary_result;freq=r.Frequencies.Frequency_Hz(:);shapes=r.Modes;
ids=find(freq<=freq(1)*(1+o.mode_cluster_relative_tolerance));
hub=model.key_nodes.hub;h=zeros(1,numel(ids));
for k=1:numel(ids),h(k)=d*shapes(6*hub-5:6*hub-3,ids(k));end
assert(norm(h)>1e-14,'Computation:HorizontalMode','First mode cluster has no horizontal hub motion.');
v=shapes(:,ids)*h'/(h*h');u=reshape(v(1:6*size(model.nodes,1)),6,[])';
zgrid=unique([model.metadata.panel_z_m(:);model.nodes(model.key_nodes.cut,3);model.nodes(hub,3)]);
phigrid=zeros(size(zgrid));
for j=1:numel(zgrid)
 nodes=find(abs(model.nodes(:,3)-zgrid(j))<1e-7);
 phigrid(j)=abs(mean(u(nodes,1:3)*d'));
end
phi=interp1(zgrid,phigrid,zquery(:),'linear');
assert(all(isfinite(phi))&&all(phi>=0));
info=sprintf('modes%s; hub-direction-normalized cluster projection',mat2str(ids'));
end

