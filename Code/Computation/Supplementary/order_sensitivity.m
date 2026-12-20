function report=order_sensitivity(outputRoot)
                                                                         
assert(~isfolder(outputRoot),'Computation:OutputExists','A fresh output directory is required.');
here=fileparts(mfilename('fullpath'));root=fileparts(fileparts(fileparts(here)));
addpath(fullfile(here,'..','Library'),'-begin');
verify_supplementary_sources();timer=tic;maxNumCompThreads(2);
p=fullfile(root,'Data','Computational','Supplementary','Paired');
b=load(fullfile(p,'B00','connection_state.mat'),'connection');b=b.connection;
n=load(fullfile(p,'B11','connection_state.mat'),'connection');n=n.connection;
assert(strcmp(b.CandidateID,'S2F046_X1_B00')&&strcmp(n.CandidateID,'S2F046_X1_B11'));
assert(isequal(b.model.nodes,n.model.nodes)&&isequal(b.model.elements,n.model.elements));
assert(isequal(b.layout.GussetConnections(:,1:9),n.layout.GussetConnections(:,1:9)));
fields={'central_t_mm','cover_t_mm','plate_package_mass_kg'};
assert(isequal(rmfield(b.layout.Gussets,fields),rmfield(n.layout.Gussets,fields)));
A=check_connections(b.model,b.EndActions,b.layout,b.catalog);
B=check_connections(b.model,b.EndActions,n.layout,n.catalog);
C=check_connections(n.model,n.EndActions,b.layout,b.catalog);
D=check_connections(n.model,n.EndActions,n.layout,n.catalog);
assert(max(abs(A.Ratios(:)-b.ScreenRatios(:)))<1e-12&&max(abs(D.Ratios(:)-n.ScreenRatios(:)))<1e-12);
keys={'Case','Element','Parent','Node','Detail'};tabs={A.GussetCases,B.GussetCases,C.GussetCases,D.GussetCases};
for j=1:4,tabs{j}=sortrows(tabs{j},keys);assert(isequal(tabs{1}(:,keys),tabs{j}(:,keys)));end
assert(height(unique(tabs{1}(:,keys)))==height(tabs{1}));
old=readtable(fullfile(p,'Postprocess','connection','connection_counterfactual_long.csv'),TextType='string');
checks={'CentralPlate','CoverPlates'};long=cell(2,1);env=cell(2,1);summary=cell(2,1);recover=0;closure=0;
for j=1:2
 f=checks{j};Q=tabs{1}(:,keys);Q.Check=repmat(string(f),height(Q),1);
 z=[tabs{1}.(f),tabs{2}.(f),tabs{3}.(f),tabs{4}.(f)];
 Q=addEffects(Q,z);long{j}=Q;
 prior=sortrows(old(old.Check==string(f),:),keys);assert(isequal(Q(:,keys),prior(:,keys)));
 recover=max(recover,max(abs([Q.R00-prior.R00;Q.R10-prior.R10;Q.R11-prior.R11])));
 e=max(z,[],1);E=table(string(f),'VariableNames',{'Check'});E=addEffects(E,e);
 keystrings=string(Q.Case)+"|E"+Q.Element+"|P"+Q.Parent+"|N"+Q.Node+"|"+string(Q.Detail);
 controlnames={'R00Controls','R10Controls','R01Controls','R11Controls'};
 for k=1:4,E.(controlnames{k})=strjoin(keystrings(abs(z(:,k)-e(k))<=1e-9),';');end
 E.BaselineToModifiedControllerSetChanged=E.R00Controls~=E.R11Controls;env{j}=E;
 closure=max(closure,max(abs([Q.CapacityFirst+Q.DemandSecond-Q.Total;Q.DemandFirst+Q.CapacitySecond-Q.Total;Q.SymmetricCapacity+Q.SymmetricDemand-Q.Total])));
 assert(all(abs(Q.SymmetricCapacity+Q.SymmetricDemand-Q.Total)<=1e-12*max(1,abs(Q.Total))));
 summary{j}=table(string(f),height(Q),max(abs(Q.Interaction)),median(abs(Q.Interaction)),...
   sum(abs(Q.CapacityFirst)>abs(Q.DemandSecond)),sum(abs(Q.CapacitySecond)>abs(Q.DemandFirst)),...
   E.Interaction,abs(E.CapacityFirst)>abs(E.DemandSecond),abs(E.CapacitySecond)>abs(E.DemandFirst),...
   'VariableNames',{'Check','Locations','MaximumAbsoluteLocalInteraction','MedianAbsoluteLocalInteraction',...
   'LocalCapacityDominantCapacityFirstCount','LocalCapacityDominantDemandFirstCount','EnvelopeInteraction',...
   'EnvelopeCapacityDominantCapacityFirst','EnvelopeCapacityDominantDemandFirst'});
end
assert(recover<=1e-12&&closure<=1e-12);mkdir(outputRoot);
writetable(vertcat(long{:}),fullfile(outputRoot,'four_state_local.csv'));
writetable(vertcat(env{:}),fullfile(outputRoot,'four_state_envelopes.csv'));
writetable(vertcat(summary{:}),fullfile(outputRoot,'order_sensitivity_summary.csv'));
outputs=dir(fullfile(outputRoot,'*.csv'));evidence=struct('Path',{},'SHA256',{});
for j=1:numel(outputs),fp=fullfile(outputs(j).folder,outputs(j).name);evidence(j)=struct('Path',fp,'SHA256',shaFile(fp));end
report=struct('SchemaVersion','order-sensitivity-result','Pass',true,'NewFESolves',0,...
 'Scope','Post-hoc fixed PM01 pair; signed-action four-state arithmetic, not population or causal identification',...
 'BaselineID',b.CandidateID,'ModifiedID',n.CandidateID,'OriginalRecoveryMaximumAbsoluteError',recover,...
 'IdentityMaximumAbsoluteError',closure,'ProtocolSHA256',shaFile(fullfile(root,'Data','Computational','Supplementary','OrderSensitivity','protocol.json')),...
 'SourceBindingSHA256',shaFile(fullfile(here,'source_manifest.json')),'OutputEvidence',evidence,...
 'Elapsed_s',toc(timer),'MATLABVersion',version,'PID',feature('getpid'));
writeJSON(fullfile(outputRoot,'run_report.json'),report);
end
function Q=addEffects(Q,z)
Q.R00=z(:,1);Q.R10=z(:,2);Q.R01=z(:,3);Q.R11=z(:,4);
Q.CapacityFirst=Q.R10-Q.R00;Q.DemandSecond=Q.R11-Q.R10;
Q.DemandFirst=Q.R01-Q.R00;Q.CapacitySecond=Q.R11-Q.R01;
Q.SymmetricCapacity=(Q.CapacityFirst+Q.CapacitySecond)/2;
Q.SymmetricDemand=(Q.DemandFirst+Q.DemandSecond)/2;
Q.Interaction=Q.R11-Q.R10-Q.R01+Q.R00;Q.Total=Q.R11-Q.R00;
end
function h=shaFile(p)
f=fopen(p,'rb');assert(f>0);c=onCleanup(@()fclose(f));md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(f),md.update(fread(f,1048576,'*uint8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
function writeJSON(p,v)
s=jsonencode(v,PrettyPrint=true);f=fopen(p,'w','n','UTF-8');assert(f>0);c=onCleanup(@()fclose(f));fprintf(f,'%s',s);
end
