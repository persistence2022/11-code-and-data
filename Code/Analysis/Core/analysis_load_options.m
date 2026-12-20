function P=analysis_load_options(configPath)
                                                                              
analysis_bootstrap();P=analysis_read_json(configPath);defaults=gp_options();
if isfield(P,'GPOptions')
 names=fieldnames(defaults);assert(isequal(sort(fieldnames(P.GPOptions)),sort(names)));
 for j=1:numel(names),assert(isequal(reshape(P.GPOptions.(names{j}),1,[]),reshape(defaults.(names{j}),1,[])),'Analysis:GPOptions','Declared GP defaults differ');end
end
P.GPOptions=defaults;
P.Methods=reshape(string(P.Methods),1,[]);P.Seeds=reshape(P.Seeds,1,[]);
P.CostCutoffs_s=reshape(P.CostCutoffs_s,1,[]);P.AdaptationFamilies=reshape(P.AdaptationFamilies,1,[]);
P.AnalysisConfigurationSHA256=analysis_hash_file(configPath);
end
