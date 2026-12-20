function report=check_reference_candidate(outputDirectory,config)
                                                                                  
t=tic;id='S2F046_X1_B01';D=jsondecode(fileread(computation_input('designs.json')));
ix=find(string({D.id})==string(id));assert(isscalar(ix));d=D(ix);
reference=fullfile(computation_root(),'Data','Computational','Records',id);
old=jsondecode(fileread(fullfile(reference,'summary.json')));
[record,state,receipt]=run_candidate(d,'cover130',config);
S=readtable(fullfile(reference,'screens.csv'),TextType='string');
A=sortrows(readtable(fullfile(reference,'stability.csv'),TextType='string'),'Case');
B=sortrows(readtable(fullfile(outputDirectory,id,'stability.csv'),TextType='string'),'Case');
assert(height(A)==88&&isequal(A.Case,B.Case)&&isequal(S.Name,record.screens.Name));
mass=abs(record.mass_kg-old.mass_kg);screen=max(abs(record.screens.ExactRatio-S.ExactRatio));
frequency=max(abs(record.frequencies_hz(:)-old.frequencies_hz(:))./old.frequencies_hz(:));
eta=max(abs(A.EtaMin-B.EtaMin)./A.EtaMin);
mask=isequal(record.screens.Applicable,logical(S.Applicable))&&isequal(record.screens.Observed,logical(S.Observed));
                                                                                
z=load(fullfile(reference,'trace.mat'),'trace');physical={'nodes','elements','members','point_masses','rigid_links','fixed_nodes','key_nodes','cases'};
modelChecks=struct();for k=1:numel(physical),key=physical{k};modelChecks.(key)=isequaln(state.model.(key),z.trace.model.(key));assert(modelChecks.(key),'Computation:ModelDifference','Physical model field changed: %s',key);end
mutated=config;mutated.fatigue.damage_target=1.01*mutated.fatigue.damage_target;rejected=false;
try,evaluate_candidate(d,'cover130',mutated,2,state);catch e,rejected=strcmp(e.identifier,'Computation:Cache');end
assert(rejected);clear state z
ticResume=tic;[replayed,~,resumed]=run_candidate(d,'cover130',config);resumeElapsed=toc(ticResume);
assert(strcmp(resumed.ResumeDisposition,'verified_complete_record')&&isequal(record.screens.ExactRatio,replayed.screens.ExactRatio));
passed=mass<1e-8&&screen<1e-10&&frequency<1e-11&&eta<1e-9&&mask&&rejected&&strcmp(record.eta_control_case,old.eta_control_case)&&record.conditionally_feasible==old.conditionally_feasible;
comparison=table(A.Case,A.EtaMin,B.EtaMin,B.EtaMin-A.EtaMin,'VariableNames',{'Case','ReferenceEta','ComputedEta','Difference'});writetable(comparison,fullfile(outputDirectory,'eta_comparison.csv'));
report=struct('Pass',passed,'CandidateID',id,'Stages',0:3,'MassAbsoluteError_kg',mass,'All16ScreensMaximumAbsoluteError',screen,...
 'SixFrequenciesMaximumRelativeError',frequency,'All88EtaMaximumRelativeError',eta,'ApplicableObservationMasksEqual',mask,...
 'PhysicalFieldsExact',modelChecks,'ChangedScientificConfigCacheRejected',rejected,'VerifiedCompleteResumePassed',true,...
 'ImplementationSHA256',config.codeSHA,'OriginalScientificPhysicsIdentitySHA256',config.originalScientificPhysicsSHA,...
 'SourceRecordSHA256',file_sha256(fullfile(reference,'completion.json')),'FreshReceiptSHA256',file_sha256(fullfile(outputDirectory,id,'completion.json')),...
 'Elapsed_s',toc(t),'ResumeElapsed_s',resumeElapsed,'ScientificFeasibility',record.conditionally_feasible,'MATLAB',version);
assert(passed,'Computation:RegressionMismatch','Packaged full candidate differs from its accepted reference.');
end
