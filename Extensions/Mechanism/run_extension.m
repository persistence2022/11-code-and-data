function report=run_extension(requestPath,outputRoot)
                                                                                 
here=fileparts(mfilename('fullpath'));addpath(fullfile(here,'Library'),'-begin');maxNumCompThreads(2);
assert(~isfolder(outputRoot)&&~isfile(outputRoot),'Use a new output directory');
request=jsondecode(fileread(requestPath));protocol=jsondecode(fileread(fullfile(here,'protocol.json')));
assert(strcmp(file_sha256(fullfile(here,'protocol.json')),request.ProtocolSHA256));
binding=jsondecode(fileread(fullfile(here,'source_binding.json')));
for j=1:numel(binding.Files),assert(strcmp(file_sha256(fullfile(here,binding.Files(j).Path)),binding.Files(j).SHA256));end
assert(strcmp(file_sha256(fullfile(here,'detail_catalog.json')),request.CatalogSHA256));
catalog0=jsondecode(fileread(fullfile(here,'detail_catalog.json')));mkdir(outputRoot);timer=tic;
entries=request.Entries;if iscell(entries),entries=[entries{:}];end
allReports=cell(numel(entries),1);allEnvelopes=cell(numel(entries),1);allSummary=cell(numel(entries),1);
for pi=1:numel(entries)
 entry=entries(pi);pairRoot=fullfile(outputRoot,entry.PairID);mkdir(pairRoot);pt=tic;
 clear states result trace
 states=cell(2,1);candidates=entry.Candidates;if iscell(candidates),candidates=[candidates{:}];end
 solveSeconds=zeros(1,2);audits=cell(2,1);recovery=zeros(1,2);primitiveError=zeros(1,2);
 for j=1:2
  candidate=candidates(j);files=candidate.Files;if iscell(files),files=[files{:}];end
  for fi=1:numel(files),assert(strcmp(file_sha256(fullfile(request.ArchiveRoot,files(fi).Path)),files(fi).SHA256));end
  folder=fullfile(request.ArchiveRoot,'Data','Computational','Records',candidate.ID);
  saved=load(fullfile(folder,'trace.mat'),'trace');trace=saved.trace;clear saved
  assert(strcmp(trace.record.id,candidate.ID)&&trace.record.completed_stage==3);
  option='baseline';if j==2,option='both130';end
  [catalog,connection]=connection_catalog(catalog0,trace.record.design.connection,option);
  layout=connection_layout(trace.model,connection,catalog);
  staticTimer=tic;result=solve_structure(trace.model,"",0);solveSeconds(j)=toc(staticTimer);
  assert(result.Audit.max_static_relative_residual<protocol.NumericalChecks.StaticResidualMaximum);
  assert(result.Audit.max_energy_relative_closure<protocol.NumericalChecks.EnergyClosureMaximum);
  stiffness=operatorIdentity(result.SystemCache);
                                                                                  
  ports=unique([layout.Flanges.Element,layout.Flanges.End;layout.GussetConnections.Element,layout.GussetConnections.End],'rows');
  use=ismember([result.EndActions.Element,result.EndActions.End],ports,'rows') & ...
      (contains(string(result.EndActions.Case),'CUT_ULS_')|startsWith(string(result.EndActions.Case),'HUBSRC_'));
  actions=result.EndActions(use,:);audits{j}=result.Audit;clear result
  check=check_connections(trace.model,actions,layout,catalog);
  original=readtable(fullfile(folder,'screens.csv'),TextType='string');originalRatio=original.ExactRatio(11:16);
  recovery(j)=max(abs(check.Ratios(:)-originalRatio(:)));assert(recovery(j)<=protocol.NumericalChecks.ConnectionRecoveryAbsoluteTolerance);
  if strcmp(entry.PairID,'S2F046_X1')
   originalPath=fullfile(request.ArchiveRoot,'Data','Computational','Supplementary','Paired',candidate.Package,'connection_state.mat');
   prior=load(originalPath,'connection');prior=prior.connection;
   t=prior.EndActions;t=t(ismember([t.Element,t.End],ports,'rows') & (contains(string(t.Case),'CUT_ULS_')|startsWith(string(t.Case),'HUBSRC_')),:);
   keys={'Case','Element','End'};t=sortrows(t,keys);a=sortrows(actions,keys);assert(isequal(string(t.Case),string(a.Case))&&isequal(t.Element,a.Element)&&isequal(t.End,a.End));
   fields={'Fx_N','Fy_N','Fz_N','Mx_Nm','My_Nm','Mz_Nm'};diff=abs(a{:,fields}-t{:,fields});
   primitiveError(j)=max(diff./max(1,abs(t{:,fields})),[],'all');assert(primitiveError(j)<=protocol.NumericalChecks.RetainedEndActionScaledTolerance);clear prior t a
  end
  states{j}=struct('model',trace.model,'layout',layout,'catalog',catalog,'actions',actions,'operators',stiffness);
  writetable(actions,fullfile(pairRoot,[candidate.Package '_signed_connection_actions.csv']));
  writetable(layout.GussetConnections,fullfile(pairRoot,[candidate.Package '_connection_ports.csv']));
  writeJSON(fullfile(pairRoot,[candidate.Package '_connection_parameters.json']),struct('Gussets',layout.Gussets,'Catalog',catalog));
  fprintf('RECOVERY %s static=%.3fs screen_error=%.4g retained_action_error=%.4g\n',candidate.ID,solveSeconds(j),recovery(j),primitiveError(j));
  clear actions check trace
 end
 b=states{1};n=states{2};clear states
 assert(isequal(b.model.nodes,n.model.nodes)&&isequal(b.model.elements,n.model.elements));
 assert(isequal(b.model.fixed_nodes,n.model.fixed_nodes)&&isequal(b.model.rigid_links,n.model.rigid_links));
 assert(isequal(b.operators,n.operators),'Stiffness/compatibility/free mapping changed');
 assert(isequal(b.layout.GussetConnections(:,1:9),n.layout.GussetConnections(:,1:9)));
 allowed={'central_t_mm','cover_t_mm','plate_package_mass_kg'};assert(isequal(rmfield(b.layout.Gussets,allowed),rmfield(n.layout.Gussets,allowed)));
 A=check_connections(b.model,b.actions,b.layout,b.catalog);
 B=check_connections(b.model,b.actions,n.layout,n.catalog);
 C=check_connections(n.model,n.actions,b.layout,b.catalog);
 D=check_connections(n.model,n.actions,n.layout,n.catalog);
 tabs={A.GussetCases,B.GussetCases,C.GussetCases,D.GussetCases};clear A B C D b n
 keys={'Case','Element','Parent','Node','Detail'};
 for j=1:4,tabs{j}=sortrows(tabs{j},keys);assert(isequal(tabs{1}(:,keys),tabs{j}(:,keys)));end
 assert(height(unique(tabs{1}(:,keys)))==height(tabs{1}));
 locals=cell(2,1);envelopes=cell(2,1);summaries=cell(2,1);names={'CentralPlate','CoverPlates'};closure=0;
 for j=1:2
  Q=tabs{1}(:,keys);Q.PairID=repmat(string(entry.PairID),height(Q),1);Q.Check=repmat(string(names{j}),height(Q),1);
  z=[tabs{1}.(names{j}),tabs{2}.(names{j}),tabs{3}.(names{j}),tabs{4}.(names{j})];Q=effects(Q,z);locals{j}=Q;
  residual=[Q.CapacityFirst+Q.DemandSecond-Q.Total,Q.DemandFirst+Q.CapacitySecond-Q.Total,Q.SymmetricCapacity+Q.SymmetricDemand-Q.Total];
  closure=max(closure,max(abs(residual)./max(1,abs(Q.Total)),[],'all'));
  E=table(string(entry.PairID),string(entry.Family),string(entry.Topology),string(entry.Category),string(names{j}),...
    'VariableNames',{'PairID','Family','Topology','Category','Check'});E=effects(E,max(z,[],1));
  keystrings=string(Q.Case)+"|E"+Q.Element+"|P"+Q.Parent+"|N"+Q.Node+"|"+string(Q.Detail);controls={'R00Controls','R10Controls','R01Controls','R11Controls'};
  for k=1:4,E.(controls{k})=strjoin(keystrings(abs(z(:,k)-max(z(:,k)))<=protocol.NumericalChecks.ControllerTieAbsoluteTolerance),';');end
  E.ControllerChanged=E.R00Controls~=E.R11Controls;envelopes{j}=E;
  S=E(:,1:5);S.Locations=height(unique(Q(:,{'Element','Parent','Node','Detail'})));S.LabelledCases=numel(unique(Q.Case));S.LocalEvaluations=height(Q);
  S.CapacityDominantFirst=sum(abs(Q.CapacityFirst)>abs(Q.DemandSecond));S.CapacityDominantReverse=sum(abs(Q.CapacitySecond)>abs(Q.DemandFirst));
  S.EqualMagnitudeFirst=sum(abs(Q.CapacityFirst)==abs(Q.DemandSecond));S.EqualMagnitudeReverse=sum(abs(Q.CapacitySecond)==abs(Q.DemandFirst));
  S.MaximumAbsoluteLocalInteraction=max(abs(Q.Interaction));S.MedianAbsoluteLocalInteraction=median(abs(Q.Interaction));
  S.EnvelopeCapacityDominantFirst=abs(E.CapacityFirst)>abs(E.DemandSecond);S.EnvelopeCapacityDominantReverse=abs(E.CapacitySecond)>abs(E.DemandFirst);summaries{j}=S;
 end
 assert(closure<=protocol.NumericalChecks.AttributionIdentityScaledTolerance);
 local=vertcat(locals{:});env=vertcat(envelopes{:});summary=vertcat(summaries{:});
 writetable(local,fullfile(pairRoot,'four_state_local.csv'));writetable(env,fullfile(pairRoot,'four_state_envelopes.csv'));writetable(summary,fullfile(pairRoot,'dominance_summary.csv'));
 pr=struct('Pass',true,'PairID',entry.PairID,'Family',entry.Family,'Topology',entry.Topology,'Category',entry.Category,...
  'NewLinearStaticFESolves',2,'NewModalSolves',0,'NewStabilitySolves',0,'WindRecomputed',false,'ScreenRecoveryMaximumAbsoluteError',max(recovery),...
  'RetainedF046ActionMaximumScaledError',max(primitiveError),'OperatorIdentitiesEqual',true,'AttributionIdentityMaximumScaledError',closure,...
  'StaticSolveElapsed_s',solveSeconds,'Elapsed_s',toc(pt),'StaticAudits',{audits});
 writeJSON(fullfile(pairRoot,'run_report.json'),pr);allReports{pi}=pr;allEnvelopes{pi}=env;allSummary{pi}=summary;
 fprintf('PAIR %d/%d %s PASS elapsed=%.3fs\n',pi,numel(entries),entry.PairID,pr.Elapsed_s);
 clear tabs locals envelopes summaries local env summary
end
writetable(vertcat(allEnvelopes{:}),fullfile(outputRoot,'envelopes.csv'));writetable(vertcat(allSummary{:}),fullfile(outputRoot,'dominance.csv'));
report=struct('Pass',true,'ProtocolSHA256',request.ProtocolSHA256,'RequestSHA256',file_sha256(requestPath),...
 'SourceBindingSHA256',file_sha256(fullfile(here,'source_binding.json')),'Pairs',numel(entries),'Families',numel(unique(string({entries.Family}))),...
 'NewLinearStaticFESolves',2*numel(entries),'NewModalSolves',0,'NewStabilitySolves',0,'WindRecomputed',false,...
 'Elapsed_s',toc(timer),'MATLABVersion',version,'PID',feature('getpid'),'PairReports',{allReports});
writeJSON(fullfile(outputRoot,'run_report.json'),report);
end
function Q=effects(Q,z)
Q.R00=z(:,1);Q.R10=z(:,2);Q.R01=z(:,3);Q.R11=z(:,4);
Q.CapacityFirst=Q.R10-Q.R00;Q.DemandSecond=Q.R11-Q.R10;Q.DemandFirst=Q.R01-Q.R00;Q.CapacitySecond=Q.R11-Q.R01;
Q.SymmetricCapacity=(Q.CapacityFirst+Q.CapacitySecond)/2;Q.SymmetricDemand=(Q.DemandFirst+Q.DemandSecond)/2;
Q.Interaction=Q.R11-Q.R10-Q.R01+Q.R00;Q.Total=Q.R11-Q.R00;
end
function out=operatorIdentity(c)
out=struct('K',hashSparse(c.k),'P',hashSparse(c.p),'Free',hashData(c.free));
end
function h=hashSparse(a)
[i,j,v]=find(a);h=hashData({size(a),i,j,v});
end
function h=hashData(a)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(getByteStreamFromArray(a));h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
function writeJSON(p,x)
f=fopen(p,'w','n','UTF-8');assert(f>0);c=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(x,PrettyPrint=true));
end
