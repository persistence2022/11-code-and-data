function report=paired_plate_mechanism(baselinePath,modifiedPath,outputRoot)
                                                                            
                                                                                          
if ~isfolder(outputRoot),mkdir(outputRoot);end
b=load(baselinePath,'linear');b=b.linear;
n=load(modifiedPath,'linear');n=n.linear;
B=b.SystemCache;N=n.SystemCache;
assert(isequal(B.k,N.k)&&isequal(B.p,N.p)&&isequal(B.free,N.free));
assert(isequal(string({b.model.cases.id}),string({n.model.cases.id})));
assert(isequal(b.model.nodes,n.model.nodes));
dm=N.m-B.m;assert(isequal(dm,spdiags(diag(dm),0,size(dm,1),size(dm,2)))&&min(diag(dm))>=0);
numMode=min(size(b.FullModes,2),numel(n.record.frequencies_hz));
rows=cell(numMode,1);modeApplicable=false(numMode,1);
for j=1:numMode
 phi=b.FullModes(:,j);baseModalMass=full(phi'*B.m*phi);deltaModalMass=full(phi'*dm*phi);
 f0=b.record.frequencies_hz(j);f1=n.record.frequencies_hz(j);
 other=setdiff(1:numMode,j);gap=min(abs(b.record.frequencies_hz(other)-f0))/f0;
 gapPassed=gap>1e-6;
 pn=n.FullModes(:,j);mac=full(abs(phi'*B.m*pn)^2/((phi'*B.m*phi)*(pn'*B.m*pn)));
 modeApplicable(j)=gapPassed&&mac>.95;
 predictedDelta=-.5*f0*deltaModalMass/baseModalMass;observedDelta=f1-f0;
 if ~modeApplicable(j),predictedDelta=NaN;end
 rows{j}=table(j,f0,f1,observedDelta,predictedDelta,baseModalMass,deltaModalMass,...
    deltaModalMass/baseModalMass,abs(predictedDelta-observedDelta),gap,mac,modeApplicable(j),...
    'VariableNames',{'Mode','Baseline_Hz','Modified_Hz','ObservedDelta_Hz','FirstOrderDelta_Hz',...
    'BaselineModalMass','AddedModalMass','RelativeAddedModalMass','AbsoluteLinearizationError_Hz',...
    'MinimumRelativeFrequencyGap','MassWeightedMAC','IndividualSensitivityApplicable'});
end
modal=vertcat(rows{:});writetable(modal,fullfile(outputRoot,'modal_mass_sensitivity.csv'));
                                                                           
                                                                           
                                                                      
deltaF=N.f-B.f;gravityF=zeros(size(deltaF));
assert(numel(b.model.point_masses)==numel(n.model.point_masses));
for j=1:numel(n.model.point_masses)
 bp=b.model.point_masses(j);np=n.model.point_masses(j);
 assert(bp.node==np.node&&strcmp(bp.group,np.group)&&isequal(bp.inertia_kg_m2,np.inertia_kg_m2));
 inc=np.mass_kg-bp.mass_kg;
 if inc==0,continue;end
 assert(strcmp(np.group,'lattice_connection')&&inc>=0);
 ids=(6*np.node-5):(6*np.node-3);
 for ci=1:numel(n.model.cases)
  lc=n.model.cases(ci);bc=b.model.cases(ci);
  assert(isequal(lc.gravity_m_s2,bc.gravity_m_s2)&&isequal(lc.gravity_groups,bc.gravity_groups));
  if startsWith(string(lc.id),'CUT_')||startsWith(string(lc.id),'HUBSRC_')
   assert(isequaln(lc.nodal(1,:),bc.nodal(1,:))&&isequal(lc.nodal(:,1),bc.nodal(:,1)));
  else
   assert(isequaln(lc.nodal,bc.nodal));
  end
  if any(ismember(string(lc.gravity_groups),["all",string(np.group)]))
   gravityF(ids,ci)=gravityF(ids,ci)+inc*lc.gravity_m_s2(:);
  end
 end
end
windF=deltaF-gravityF;
ug=solveIncrement(B,gravityF);uw=solveIncrement(B,windF);ut=solveIncrement(B,deltaF);
actual=n.FullU-b.FullU;
closure=norm(actual-ug-uw,'fro')/max(norm(actual,'fro'),1);
assert(closure<1e-7&&norm(ut-ug-uw,'fro')/max(norm(ut,'fro'),1)<1e-10);
hub=n.model.key_nodes.hub;hi=(6*hub-5):(6*hub-3);cases=string({n.model.cases.id})';
nc=numel(cases);tab=table(cases,vecnorm(deltaF)',vecnorm(gravityF)',vecnorm(windF)',...
    actual(hi(1),:)',actual(hi(2),:)',actual(hi(3),:)',...
    ug(hi(1),:)',ug(hi(2),:)',ug(hi(3),:)',uw(hi(1),:)',uw(hi(2),:)',uw(hi(3),:)',...
    'VariableNames',{'Case','TotalLoadIncrementNorm','GravityIncrementNorm','WindIncrementNorm',...
    'HubDeltaX_m','HubDeltaY_m','HubDeltaZ_m','GravityDeltaX_m','GravityDeltaY_m','GravityDeltaZ_m',...
    'WindDeltaX_m','WindDeltaY_m','WindDeltaZ_m'});
writetable(tab,fullfile(outputRoot,'static_increment_decomposition.csv'));
node=(1:size(n.model.nodes,1))';dmNode=diag(dm);dmNode=dmNode(1:6:6*numel(node));
phi=b.FullModes(:,1);phi=reshape(phi(1:6*numel(node)),6,[])';
participation=dmNode.*sum(phi(:,1:3).^2,2);
massTable=table(node,n.model.nodes(:,3),dmNode,participation,...
 'VariableNames',{'Node','Height_m','AddedPlateMass_kg','FirstModeAddedModalMass'});
writetable(massTable,fullfile(outputRoot,'height_modal_mass.csv'));
assert(abs(sum(participation)-modal.AddedModalMass(1))<1e-9*max(1,modal.AddedModalMass(1)));
report=struct('SchemaVersion','paired-plate-mechanism','Pass',true,...
 'BaselinePath',baselinePath,'BaselineSHA256',fileSHA(baselinePath),...
 'ModifiedPath',modifiedPath,'ModifiedSHA256',fileSHA(modifiedPath),...
 'SourceSHA256',fileSHA(mfilename('fullpath')+".m"),'FixedKandConstraints',true,...
 'AddedMassPSD',true,'Cases',nc,'Modes',numMode,...
 'IndividualModeSensitivityComplete',all(modeApplicable),'IneligibleModes',find(~modeApplicable),...
 'PassMeaning','Fixed K, positive added mass and exact static decomposition; individual-mode estimates have their own applicability flags',...
 'StaticIncrementClosure',closure,'SpecifiedMassIncrement_kg',n.record.mass_kg-b.record.mass_kg,...
 'FirstModeObservedDelta_Hz',modal.ObservedDelta_Hz(1),...
 'FirstModePredictedDelta_Hz',modal.FirstOrderDelta_Hz(1),...
 'AllFrequenciesNonincreasing',all(modal.ObservedDelta_Hz<=1e-10),...
 'Scope','Fixed prescribed joint law; existing plate mass placement; fixed-rule selected explanatory pair');
f=fopen(fullfile(outputRoot,'mechanism_report.json'),'w','n','UTF-8');assert(f>0);c=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(report,PrettyPrint=true));
end
function u=solveIncrement(C,f)
 q=zeros(size(C.p,2),size(f,2));pr=C.p'*f;q(C.free,:)=C.cholK\(C.cholK'\pr(C.free,:));u=C.p*q;
end
function h=fileSHA(p)
f=fopen(p,'rb');assert(f>0);c=onCleanup(@()fclose(f));md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(f),md.update(fread(f,1048576,'*uint8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
