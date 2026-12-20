function [ratio,rows]=upper_stress_ratio(model,continuous)
parents=unique(continuous.Parent(continuous.Group=="tube"));out=cell(numel(parents),1);
for j=1:numel(parents)
 id=parents(j);m=model.members([model.members.parent_id]==id);material=q355_material(m.thickness_m);
 q=continuous(continuous.Parent==id,:);[stress,ix]=max(q.ContinuousPeakNominalSigma_Pa);
 out{j}=table(id,m.thickness_m,stress,material.f_Pa,stress/material.f_Pa,q.Case(ix),...
  'VariableNames',{'Parent','Thickness_m','NominalNormalStress_Pa','DesignStrength_Pa','NormalStressRatio','ControlCase'});
end
rows=vertcat(out{:});assert(~isempty(rows));ratio=max(rows.NormalStressRatio);
end
