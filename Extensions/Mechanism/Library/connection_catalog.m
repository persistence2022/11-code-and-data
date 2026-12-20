function [catalog,connection,audit]=connection_catalog(baseCatalog,connection,option)
                                                                        
if nargin<3,option='baseline';end
names=["baseline","central130","cover130","both130"];
assert(isscalar(string(option))&&ismember(string(option),names),'Computation:Option','Unknown plate package.');
assert(connection.flange_bolt_count==32&&strcmp(connection.gusset_set,'18_6'));
catalog=baseCatalog;fields=["dtj_central_t_mm","dtj_cover_t_mm","ctj_central_t_mm","ctj_cover_t_mm"];
details=["DTJ18","DTJ18","CTJ6","CTJ6"];local=["central_t_mm","cover_t_mm","central_t_mm","cover_t_mm"];
rows=cell(4,1);
for j=1:4
 ix=find(string({catalog.gussets.id})==details(j));assert(isscalar(ix));
 old=baseCatalog.gussets(ix).(local(j));target=old;
 if (contains(string(option),'central')&&contains(local(j),'central'))||...
    (contains(string(option),'cover')&&contains(local(j),'cover'))||string(option)=="both130"
  target=ceil(1.3*old);
 end
 assert(target==fix(target)&&target>0&&target<=100);
 if isfield(connection,fields(j)),assert(connection.(fields(j))==target,'Computation:ConflictingInput','Explicit thickness differs from selected package.');end
 connection.(fields(j))=target;catalog.gussets(ix).(local(j))=target;
 q=catalog.q355_design_strength_table;k=find(target<=q.upper_thickness_mm,1);assert(isscalar(k));
 rows{j}=table(fields(j),details(j),local(j),old,target,q.f_MPa(k),q.fv_MPa(k),q.fy_MPa(k),...
  'VariableNames',{'InputField','Detail','CatalogField','BaselineThickness_mm','Thickness_mm','DesignNormal_MPa','DesignShear_MPa','Yield_MPa'});
end
connection.plate_option=char(option);
audit=struct('Option',char(option),'Table',vertcat(rows{:}),'ReferenceAlpha',1,...
 'NominalThicknessStatus','Specified integer-millimetre plate options.',...
 'ConnectionStiffnessRule','Declared rotational spring scenario; thickness changes specified mass and source-formula capacity, not spring calibration.',...
 'ChangedCatalogFieldsOnly',true);
end
