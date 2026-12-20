function report=run_computation(action,outputDirectory,varargin)
                                                                         
here=fileparts(mfilename('fullpath'));addpath(fullfile(here,'Library'),'-begin');
maxNumCompThreads(2);
if string(action)=="verify"
 m=verify_computation_sources();report=struct('Pass',true,'Scope','Current packaged code/input byte verification only',...
  'ImplementationSHA256',m.ImplementationSHA256,'Files',numel(m.Files),'MATLAB',version,'EngineComputations',0);return;
end
assert(nargin>=2&&strlength(string(outputDirectory))>0);
assert(~isfolder(outputDirectory)&&~isfile(outputDirectory),'Computation:OutputExists','Choose a new output directory.');
config=initialize_computation(outputDirectory);
switch string(action)
 case "contracts"
  report=check_computation_contracts(outputDirectory,config);
 case "regression"
  report=check_reference_candidate(outputDirectory,config);
 case "candidate"
  assert(~isempty(varargin),'Computation:CandidateID','Provide a declared candidate ID');
  D=jsondecode(fileread(computation_input('designs.json')));ix=find(string({D.id})==string(varargin{1}));assert(isscalar(ix));d=D(ix);
  option=package_option(d);if numel(varargin)>1,config.alpha=varargin{2};end
  [record,~,receipt]=run_candidate(d,option,config);
  report=struct('Pass',receipt.Pass,'Scope','One newly evaluated declared candidate; feasibility is reported separately',...
   'CandidateID',d.id,'ScientificFeasibility',record.conditionally_feasible,'ImplementationSHA256',config.codeSHA);
 case "batch"
  assert(~isempty(varargin),'Computation:CandidateIDs','Provide an explicit candidate-ID list');
  ids=string(varargin{1});assert(numel(ids)>=1&&numel(unique(ids))==numel(ids));
  D=jsondecode(fileread(computation_input('designs.json')));rows=cell(numel(ids),1);
  for j=1:numel(ids)
   ix=find(string({D.id})==ids(j));assert(isscalar(ix));d=D(ix);
   [record,state,receipt]=run_candidate(d,package_option(d),config);clear state
   rows{j}=struct('CandidateID',d.id,'Pass',receipt.Pass,'ScientificFeasibility',record.conditionally_feasible);
  end
  report=struct('Pass',true,'Scope','Explicit newly evaluated candidate batch','Candidates',{rows},'ImplementationSHA256',config.codeSHA);
 otherwise
  error('Computation:Action','Choose verify, contracts, regression, candidate or batch.');
end
if ~isfolder(outputDirectory),mkdir(outputDirectory);end
write_report(fullfile(outputDirectory,'run_report.json'),report);
end
function option=package_option(d)
if isfield(d,'connection_package'),p=string(d.connection_package);else,p=extractAfter(string(d.id),strlength(string(d.id))-3);end
keys=["B00","B10","B01","B11"];values=["baseline","central130","cover130","both130"];
ix=find(keys==p);assert(isscalar(ix));option=char(values(ix));
end
function write_report(p,r)
s=jsonencode(r,PrettyPrint=true);f=fopen(p,'w','n','UTF-8');assert(f>0);cl=onCleanup(@()fclose(f));fprintf(f,'%s',s);
end
