function material = q355_material(thickness_m, sourcePath)
                                                            
                                                                          
                                                                            
                                                                          
                                                                               
                                                                              
if nargin < 2 || strlength(string(sourcePath)) == 0
    sourcePath = computation_input('q355_strength_table.json');
end
if ~isnumeric(thickness_m) || ~isreal(thickness_m) || isempty(thickness_m) || ...
        any(~isfinite(thickness_m(:))) || any(thickness_m(:)<=0 | thickness_m(:)>0.1)
    error('Computation:Q355ThicknessRange','Thickness must be real, finite and in 0 < t <= 0.100 m; no extrapolation.');
end
source = jsondecode(fileread(sourcePath));
rows = source.rows;
lower = [rows.thickness_min_exclusive_mm];
upper = [rows.thickness_max_inclusive_mm];
assert(isequal(lower,[0 16 40 63 80]) && isequal(upper,[16 40 63 80 100]),...
    'Computation:Q355Source','Unexpected thickness intervals in material source.');
assert(source.nominal_grade_yield_MPa==355 && all(strcmp({rows.grade},'Q355')),...
    'Computation:Q355Source','The supplied material source must be Q355.');
material = struct('thickness_m',double(thickness_m),'thickness_mm',double(thickness_m)*1000,...
    'band_index',zeros(size(thickness_m)),'f_Pa',zeros(size(thickness_m)),...
    'fv_Pa',zeros(size(thickness_m)),'fy_Pa',zeros(size(thickness_m)),...
    'nominal_grade_yield_Pa',355e6,'source_path',char(sourcePath),...
    'standard',source.standard,'table_location',source.location,...
    'table_normative_status',source.table_normative_status);
for i=1:numel(rows)
    mask = thickness_m>lower(i)/1000 & thickness_m<=upper(i)/1000;
    material.band_index(mask)=i;
    material.f_Pa(mask)=rows(i).f_MPa*1e6;
    material.fv_Pa(mask)=rows(i).fv_MPa*1e6;
    material.fy_Pa(mask)=rows(i).fy_MPa*1e6;
end
assert(all(material.band_index(:)>0),'Computation:Q355Source','A valid thickness did not match any interval.');
end
