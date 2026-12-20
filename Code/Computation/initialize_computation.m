function config=initialize_computation(outputDirectory)
                                                                              
here=fileparts(mfilename('fullpath'));addpath(fullfile(here,'Library'),'-begin');
manifest=verify_computation_sources();root=computation_root();
c=jsondecode(fileread(computation_input('configuration.json')));
config=struct();config.root=root;config.runRoot=char(outputDirectory);
config.parameters=computation_input('parameters.json');
config.upper=computation_input('upper_reference_module.json');
config.fatigue=c.fatigue;
config.fatigue.source_path=computation_input('markov_normalized_long.csv');
config.fatigue.r3root=fileparts(config.fatigue.source_path);
config.referenceFatigue=reshape(c.referenceFatigue,1,[]);
config.alpha=c.alpha;config.registeredAlphaScenarios=reshape(c.registeredAlphaScenarios,1,[]);
config.hubSource=readtable(computation_input('hub_source_actions.csv'),TextType='string');
assert(height(config.hubSource)==16);
for key=["Fx_N","Fy_N","Fz_N","Mx_Nm","My_Nm","Mz_Nm","elevation_m","source_row"]
 assert(isequal(config.hubSource.(key),reshape([c.hubSource.(key)],[],1)),...
  'Computation:HubSource','Configuration and source-table numbers disagree');
end
config.baseCatalog=detail_catalog();config.mechanicsRoot=here;
config.sourceManifest=fullfile(here,'source_manifest.json');
config.codeSHA=manifest.ImplementationSHA256;
config.originalScientificPhysicsSHA=c.OriginalScientificPhysicsIdentitySHA256;
config.stop_on_exact_failure=false;config.retainFullState=false;config.exportNativeReference=false;
assert(config.alpha==1&&numel(config.referenceFatigue)==3);
end
