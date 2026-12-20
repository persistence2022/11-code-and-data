function result=run_study(domain,action,varargin)
                                                                       
                                                                           
root=fileparts(mfilename('fullpath'));savedPath=path;
restorePath=onCleanup(@()path(savedPath));            
maxNumCompThreads(2);
switch string(domain)
 case {"computation","analysis"}
  addpath(fullfile(root,'Code'),'-begin');
  result=run_research(domain,action,varargin{:});
 case "reference"
  assert(numel(varargin)==1,'Study:Arguments','Supply one new output directory.');
  addpath(fullfile(root,'Extensions','Cost_Reference'),'-begin');
  result=run_cost_reference(action,varargin{1});
 case "mechanism"
  assert(numel(varargin)==1,'Study:Arguments','Supply one new output directory.');
  addpath(fullfile(root,'Extensions','Mechanism'),'-begin');
  result=run_mechanism_extension(varargin{1},root,action);
 case "confirmation"
  assert(numel(varargin)==1,'Study:Arguments','Supply one new output directory.');
  addpath(fullfile(root,'Extensions','Independent_Families'),'-begin');
  result=run_confirmation_extension(action,varargin{1},root);
 otherwise
  error('Study:Domain','Choose computation, analysis, reference, mechanism or confirmation.');
end
end
