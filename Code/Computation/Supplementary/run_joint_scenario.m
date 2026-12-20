function report=run_joint_scenario(scope,selectionIndex,alpha,outputDirectory)
                                                                          
                                                                         
here=fileparts(mfilename('fullpath'));root=fileparts(fileparts(fileparts(here)));
addpath(fullfile(here,'..'),'-begin');addpath(fullfile(here,'..','Library'),'-begin');
verify_supplementary_sources();maxNumCompThreads(2);
assert(ismember(string(scope),["Registered","OptimumFollowup"])&&ismember(alpha,[.1,10]));
assert(~isfolder(outputDirectory)&&~isfile(outputDirectory));
base=fullfile(root,'Data','Computational','Supplementary','JointScenarios',char(scope));
if string(scope)=="Registered",request=fullfile(base,'selection.json');else,request=fullfile(base,'Request','request.json');end
r=jsondecode(fileread(request));s=r.Selections(selectionIndex);id=string(s.SourceID);
D=jsondecode(fileread(computation_input('designs.json')));ix=find(string({D.id})==id);assert(isscalar(ix));d=D(ix);
keys=["B00","B10","B01","B11"];options=["baseline","central130","cover130","both130"];j=find(keys==string(d.connection_package));assert(isscalar(j));
c=initialize_computation(outputDirectory);c.alpha=alpha;
[record,state,receipt]=run_candidate(d,char(options(j)),c);clear state
ref=readtable(fullfile(base,'Summary','cases.csv'),TextType='string');k=find(ref.SourceID==id & ref.Alpha==alpha);assert(isscalar(k));
screen=readtable(fullfile(base,'Summary','screens_long.csv'),TextType='string');
z=screen(screen.SourceID==id & screen.Alpha==alpha,:);assert(height(z)==16);
assert(isequal(string(z.Name),string(record.screens.Name)));
visible=record.screens.Applicable;err=max(abs(z.ExactRatio(visible)-record.screens.ExactRatio(visible)));
assert(err<1e-9&&abs(record.mass_kg-ref.SpecifiedMass_kg(k))<1e-8);
assert(abs(record.frequencies_hz(1)-ref.f1_Hz(k))<1e-10&&abs(record.eta_min-ref.EtaMinimum(k))/ref.EtaMinimum(k)<1e-9);
report=struct('Pass',receipt.Pass,'CandidateID',char(id),'Alpha',alpha,'SelectionScope',char(scope),...
 'NewFESolves',1,'AllApplicableScreenMaximumAbsoluteError',err,'ScientificFeasibility',record.conditionally_feasible,...
 'ImplementationSHA256',c.codeSHA,'OriginalReferenceSHA256',file_sha256(fullfile(base,'Summary','cases.csv')));
write_json(fullfile(outputDirectory,'run_report.json'),report);
end
