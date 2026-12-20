function [metrics,rows]=section_metrics(model,continuous)
                                                                         
                                                                           
                                                                    
parents=unique(continuous.Parent(startsWith(continuous.Group,'lattice_')));out=cell(numel(parents),1);
for j=1:numel(parents)
 id=parents(j);a=model.members([model.members.parent_id]==id);e=model.elements(a.element_ids(1));
 D=e.outer_diameter_m;t=e.thickness_m;A=pi*(D^2-(D-2*t)^2)/4;I=pi*(D^4-(D-2*t)^4)/64;
 material=q355_material(t);part=continuous(continuous.Parent==id,:);[stress,ix]=max(part.ContinuousPeakNominalSigma_Pa);
 p=a.panel;L=a.construction_span_m;limit=180;if strcmp(a.group,'lattice_leg'),limit=150;end
 compression=min(part.Nmin_N)<-1e-4;if ~compression,limit=350;end
 slender=L/sqrt(I/A);out{j}=table(id,string(a.group),p,D,t,stress,material.f_Pa,stress/material.f_Pa,...
 (D/t)/(100*235/355),L,slender,limit,slender/limit,string(part.Case(ix)),...
 'VariableNames',{'Parent','Group','Panel','D_m','t_m','NominalStress_Pa','f_Pa','NormalStressRatio','DtRatio',...
 'FullSpan_m','Slenderness','SlendernessLimit','SlendernessRatio','StressControlCase'});
end
rows=vertcat(out{:});metrics=struct('normal_stress_ratio',max(rows.NormalStressRatio),...
 'dt_ratio',max(rows.DtRatio),'full_span_slenderness_ratio',max(rows.SlendernessRatio),...
 'member_strength_stability_complete',false,'length_basis','Conservative full panel spans; geometric stability separately screened; no code effective-length certification');
end
