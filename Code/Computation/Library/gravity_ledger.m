function rows=gravity_ledger(model,ledger)
                                                                           
rows=cell(numel(model.cases),1);
for k=1:numel(model.cases)
 c=model.cases(k);groups=string(c.gravity_groups);allGroups=any(groups=="all");
 selected=0;conn=0;lower=0;upper=0;
 for i=1:numel(model.elements)
  e=model.elements(i);if ~(allGroups||any(groups==string(e.group))),continue;end
  L=norm(model.nodes(e.n2,:)-model.nodes(e.n1,:));D=e.outer_diameter_m;t=e.thickness_m;
  m=pi/4*(D^2-(D-2*t)^2)*L*e.density_kg_m3*e.gravity_mass_factor;selected=selected+m;
  if startsWith(e.group,'lattice_'),lower=lower+m;else,upper=upper+m;end
 end
 for p=model.point_masses
  if allGroups||any(groups==string(p.group))
   selected=selected+p.mass_kg;
   if strcmp(p.group,'lattice_connection'),conn=conn+p.mass_kg;end
  end
 end
 active=norm(c.gravity_m_s2)>0;
 if startsWith(c.id,'CUT_')
  assert(any(groups=="lattice_connection"),'Computation:ConnectionGravity','Final CUT case omitted specified connection gravity.');
  assert(abs(conn-ledger.ActualExplicitPointMass_kg)<1e-6);
  assert(upper==0,'Computation:UpperGravity','Upper tube gravity duplicated in interface case.');
 end
 rows{k}=table(string(c.id),active,selected,lower,upper,conn,selected*norm(c.gravity_m_s2),...
  'VariableNames',{'Case','GravityActive','SelectedGravityMass_kg','SelectedLatticeBeamMass_kg','SelectedUpperBeamMass_kg','SelectedConnectionMass_kg','BodyForceMagnitude_N'});
end
rows=vertcat(rows{:});
end
