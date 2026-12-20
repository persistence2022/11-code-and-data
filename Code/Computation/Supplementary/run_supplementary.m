function report=run_supplementary(action,outputDirectory)
                                                                             
here=fileparts(mfilename('fullpath'));root=fileparts(fileparts(fileparts(here)));
addpath(fullfile(here,'..'),'-begin');addpath(fullfile(here,'..','Library'),'-begin');
maxNumCompThreads(2);m=verify_supplementary_sources();verify_computation_sources();
if string(action)=="verify"
 report=struct('Pass',true,'Files',numel(m.Files),'NewFESolves',0,'Scope','Packaged supplement source and data identity');return
end
assert(nargin>=2&&~isfolder(outputDirectory)&&~isfile(outputDirectory),'Supplement:OutputExists','Use a new output directory');
p=fullfile(root,'Data','Computational','Supplementary','Paired');
switch string(action)
 case "paired"
  mkdir(outputDirectory);
  a=paired_plate_mechanism(fullfile(p,'B00','linear_state.mat'),fullfile(p,'B11','linear_state.mat'),fullfile(outputDirectory,'Linear'));
  b=connection_capacity_decomposition(fullfile(p,'B00','connection_state.mat'),fullfile(p,'B11','connection_state.mat'),fullfile(outputDirectory,'Connection'));
  report=struct('Pass',a.Pass&&b.Pass,'NewFESolves',0,'Scope','Recomputed saved-state fixed-pair decomposition','Linear',a,'Connection',b);
 case "order"
  report=order_sensitivity(outputDirectory);
 otherwise
  error('Supplement:Action','Choose verify, paired or order. Joint scenarios use the candidate action with explicit alpha.');
end
end
