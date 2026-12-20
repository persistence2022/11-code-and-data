function o = load_defaults(options)
                                                                
if nargin<1,options=struct;end
o=jsondecode(fileread(computation_input('load_contract.json')));
names=fieldnames(options);for i=1:numel(names),o.(names{i})=options.(names{i});end
o.source_file=computation_input('interface_cases.json');
if isfield(options,'source_file'),o.source_file=options.source_file;end
assert(all(ismember(o.angles_deg,[0,45])),'Computation:WindAngle','Only registered square-tower directions 0 and45 degrees are implemented.');
assert(all(ismember(o.wind_signs,[-1,1]))&&o.basic_pressure_kPa>0);
assert(o.circular_multiplier>=.6&&o.circular_multiplier<=.8);
assert(o.wind_pressure_scale>0&&o.beta_scale>0);
end
