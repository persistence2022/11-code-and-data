function report=analysis_common_prefix(root,newOutputDirectory)
                                                                          
                                                                            
analysis_bootstrap();maxNumCompThreads(2);dest=char(newOutputDirectory);
assert(~isfolder(dest)&&~isfile(dest),'Analysis:Overwrite','Output already exists');
protocolPath=fullfile(root,'Data','Analysis','diagnostic_protocol.json');
protocol=readjson(protocolPath);assert(protocol.Exploratory&&~protocol.NewIndependentValidation);
amendPath=fullfile(root,'Data','Analysis','diagnostic_seed.json');amend=readjson(amendPath);
assert(amend.Seed==2026101831);
identity=analysis_bootstrap();resolved=identity.Resolved;
config=readjson(fullfile(root,'Data','Analysis','configuration.json'));P=gp_options();
fields=fieldnames(P);assert(isequal(sort(fields),sort(fieldnames(config.GPOptions))));
for k=1:numel(fields),name=fields{k};assert(isequal(reshape(P.(name),1,[]),reshape(config.GPOptions.(name),1,[])));end
regression=algebra_regression(P);assert(regression.Pass);
prep=fullfile(root,'Data','Analysis','Prepared');prepReport=readjson(fullfile(prep,'preparation_report.json'));
cp=fullfile(prep,'catalogue','catalogue.mat');vp=fullfile(prep,'vault','sealed_vault.mat');
assert(strcmp(hashfile(cp),prepReport.CatalogueSHA256)&&strcmp(hashfile(vp),prepReport.VaultSHA256));
a=load(cp,'C');C=a.C;a=load(vp,'truth');truth=a.truth;
test=find(C.TestMask);assert(numel(test)==384&&numel(unique(C.Family(test)))==16);
mkdir(dest);mkdir(fullfile(dest,'predictions'));writejson(fullfile(dest,'gp_algebra_regression.json'),regression);
rows={};screenRows={};exposureRows={};fitRows={};familyRows={};sources=struct('Path',{},'SHA256',{});whole=tic;
for seed=83001:83020
 source=fullfile(root,'Results','Analysis','Search','trajectories',sprintf('UpdatedARD_%d.mat',seed));
 a=load(source,'state');state=a.state;assert(state.Seed==seed&&string(state.Method)=="UpdatedARD");
 sources(end+1)=struct('Path',source,'SHA256',hashfile(source));            
 for prefix=[12 48 120]
  ids=state.IDs(1:prefix);assert(~any(C.TestMask(ids))&&numel(unique(ids))==prefix);
  Y=state.Y(1:prefix,:);app=C.Applicable(ids,:);obs=state.Observed(1:prefix,:);
  assert(all(isnan(Y(~app|~obs))));assert(all(isfinite(Y(app&obs))));
                                                                       
  expected=truth(ids,:);assert(max(abs(Y(app&obs)-expected(app&obs)))<1e-12);
  Y(:,C.ScreenStage==0)=NaN;
  for representation=["shared_basic37","shared_plus_derived49"]
   F=C.FGeometry;if representation=="shared_plus_derived49",F=C.FAugmented;end
   timer=tic;[relative,tuning]=gp_tune_partial_ard(F(ids,:),C.Topology(ids),Y,C.Family(ids),P);
   [mu,sd,model]=gp_partial_gp(F(ids,:),C.Topology(ids),Y,F(test,:),C.Topology(test),relative,P);elapsed=toc(timer);
   [metric,screen,~]=gp_prediction_metrics(mu,sd,truth(test,:),C.Applicable(test,:),C.ScreenStage,C.BaseRatio(test,:));
   metric.Seed=seed;metric.Prefix=prefix;metric.Representation=representation;metric.FitElapsed_s=elapsed;
   rows{end+1}=struct2table(metric);            
   screen.Seed=repmat(seed,height(screen),1);screen.Prefix=repmat(prefix,height(screen),1);
   screen.Representation=repmat(representation,height(screen),1);screen.ScreenName=string(C.ScreenNames(:));screenRows{end+1}=screen;            
   for j=1:numel(C.ScreenStage)
    exposureRows{end+1}=table(seed,prefix,representation,j,string(C.ScreenNames(j)),model.ObservedCounts(j),...
     'VariableNames',{'Seed','Prefix','Representation','ScreenIndex','ScreenName','TrainingObservedN'});            
   end
   fitRows{end+1}=table(seed,prefix,representation,size(F,2),elapsed,tuning.Loss,tuning.Trials,...
    'VariableNames',{'Seed','Prefix','Representation','FeatureCount','FitElapsed_s','TuningLoss','TuningTrials'});            
   for family=reshape(unique(string(C.Family(test))),1,[])
    use=string(C.Family(test))==family;
    fm=gp_prediction_metrics(mu(use,:),sd(use,:),truth(test(use),:),C.Applicable(test(use),:),C.ScreenStage,C.BaseRatio(test(use),:));
    familyRows{end+1}=table(seed,prefix,representation,family,fm.RatioMAE,fm.CriticalRatioMAE,fm.Coverage95,...
     'VariableNames',{'Seed','Prefix','Representation','Family','RatioMAE','CriticalRatioMAE','Coverage95'});            
   end
   prediction=struct('Seed',seed,'Prefix',prefix,'Representation',representation,'TrainingIDs',ids,'TrainingY',Y,...
    'TestIDs',test,'mu',mu,'sd',sd,'RelativeLengths',relative,'Model',model,'Tuning',tuning,'FitElapsed_s',elapsed);
   save(fullfile(dest,'predictions',sprintf('%s_%d_q%d.mat',representation,seed,prefix)),'prediction','-v7');
  end
 end
end
metrics=vertcat(rows{:});screens=vertcat(screenRows{:});exposure=vertcat(exposureRows{:});fits=vertcat(fitRows{:});families=vertcat(familyRows{:});
writetable(metrics,fullfile(dest,'metrics.csv'));writetable(screens,fullfile(dest,'screen_metrics.csv'));
writetable(exposure,fullfile(dest,'training_exposure.csv'));writetable(fits,fullfile(dest,'fit_costs.csv'));writetable(families,fullfile(dest,'family_metrics.csv'));
stream=RandStream('mt19937ar','Seed',amend.Seed);draws=randi(stream,20,2000,20);writematrix(draws,fullfile(dest,'seed_bootstrap_indices.csv'));
fields={'RatioMAE','CriticalRatioMAE','NearBoundaryRatioMAE','Coverage95','Brier','TP','FP','FN','TN'};pairs={};summary={};
for prefix=[12 48 120]
 g=sortrows(metrics(metrics.Prefix==prefix&metrics.Representation=="shared_basic37",:),'Seed');
 m=sortrows(metrics(metrics.Prefix==prefix&metrics.Representation=="shared_plus_derived49",:),'Seed');assert(isequal(g.Seed,m.Seed));
 for k=1:numel(fields)
  field=fields{k};delta=m.(field)-g.(field);defined=isfinite(delta);point=mean(delta(defined));
  sampled=delta(draws);boot=mean(sampled,2,'omitnan');boot=sort(boot(isfinite(boot)));
  ci=interp1(1:numel(boot),boot,1+[.025 .975]*(numel(boot)-1));
  summary{end+1}=table(prefix,string(field),point,ci(1),ci(2),sum(defined),numel(boot),...
   'VariableNames',{'Prefix','Metric','AugmentedMinusBasic','Lower95','Upper95','DefinedPairs','FiniteBootstrapDraws'});            
  for z=1:20,pairs{end+1}=table(prefix,string(field),g.Seed(z),g.(field)(z),m.(field)(z),delta(z),...
   'VariableNames',{'Prefix','Metric','Seed','Basic','Augmented','AugmentedMinusBasic'});end            
 end
end
writetable(vertcat(summary{:}),fullfile(dest,'paired_seed_intervals.csv'));writetable(vertcat(pairs{:}),fullfile(dest,'paired_seed_values.csv'));
analysis_bootstrap();
report=struct('Pass',true,'Exploratory',true,'NewIndependentTest',false,'PrimaryRulesChanged',false,'ReferenceFilesWritten',0,...
 'ReferenceImplementationPreserved',true,'Teacher','UpdatedARD','Seeds',20,'Prefixes',[12 48 120],'Fits',height(fits),'TestCandidates',384,'TestFamilies',16,...
 'CommonLabelsPerPair',true,'NewFESolves',0,'Elapsed_s',toc(whole),'MATLABVersion',version,'MATLABRelease',version('-release'),...
 'ProtocolSHA256',hashfile(protocolPath),'SeedAmendmentSHA256',hashfile(amendPath),'SourceSHA256',hashfile([mfilename('fullpath') '.m']),...
 'CatalogueSHA256',hashfile(cp),'VaultSHA256',hashfile(vp),'ResolvedGP',resolved,'TeacherSources',sources,...
 'IntervalScope','Paired-seed resampling on the already used fixed test, conditional on catalogue and teacher policy; not independent physical or fresh-test uncertainty');
writejson(fullfile(dest,'run_report.json'),report);
end

function report=algebra_regression(P)
                                                                              
                                                            
X=[0 1;1 2;2 0];Q=[.4 .6;1.5 1.2];cat=["N";"N";"V"];qc=["N";"V"];
Y=[.4 .8 NaN NaN;.7 .3 .2 NaN;1.2 .9 NaN NaN];rel=[.75 1.25];
[mu,sd,info]=gp_partial_gp(X,cat,Y,Q,qc,rel,P);
center=mean(X);scale=std(X,0,1);Z=(X-center)./scale;Zq=(Q-center)./scale;ell=sqrt(2)*rel;
K=zeros(3);Ks=zeros(2,3);
for i=1:3,for j=1:3,d=norm((Z(i,:)-Z(j,:))./ell);K(i,j)=(1+sqrt(5)*d+5*d*d/3)*exp(-sqrt(5)*d)*exp(-double(cat(i)~=cat(j))/P.CategoryLength);end,end
for i=1:2,for j=1:3,d=norm((Zq(i,:)-Z(j,:))./ell);Ks(i,j)=(1+sqrt(5)*d+5*d*d/3)*exp(-sqrt(5)*d)*exp(-double(qc(i)~=cat(j))/P.CategoryLength);end,end
target=log1p(Y(:,1:2))-log(2);ym=mean(target);ys=max(std(target,0,1),P.MinimumOutputScale);V=inv(K+(P.NoiseSD^2+P.InitialJitter)*eye(3));           
em=(Ks*V*((target-ym)./ys)).*ys+ym;es=sqrt(max(1-diag(Ks*V*Ks'),P.LatentVarianceFloor)).*ys;
meanError=max(abs(mu(:,1:2)-em),[],'all');sdError=max(abs(sd(:,1:2)-es),[],'all');
assert(meanError<1e-11&&sdError<1e-11);assert(isequal(info.ObservedCounts,[3 3 1 0]));
assert(all(abs(mu(:,3)-(log1p(.2)-log(2)))<1e-14)&&all(sd(:,3)==P.PriorSD));
assert(all(mu(:,4)==P.PriorMu)&&all(sd(:,4)==P.PriorSD));
report=struct('Pass',true,'MeanMaxError',meanError,'SDMaxError',sdError,'Tolerance',1e-11,...
 'ZeroOneManyObservedOutputsPassed',true,'SharedMaskFactorizationPassed',true,'NewScientificData',false);
end
function x=readjson(p),f=fopen(p,'rb');assert(f>=0);c=onCleanup(@()fclose(f));b=fread(f,Inf,'*uint8')';if numel(b)>=3&&isequal(b(1:3),uint8([239 187 191])),b=b(4:end);end;x=jsondecode(native2unicode(b,'UTF-8'));end
function writejson(p,x),assert(~isfile(p));f=fopen(p,'wb');assert(f>=0);c=onCleanup(@()fclose(f));fwrite(f,unicode2native(jsonencode(x,PrettyPrint=true),'UTF-8'),'uint8');end
function h=hashfile(p),f=fopen(p,'rb');assert(f>=0);c=onCleanup(@()fclose(f));d=java.security.MessageDigest.getInstance('SHA-256');while ~feof(f),b=fread(f,1048576,'*uint8');if ~isempty(b),d.update(typecast(b,'int8'));end,end;h=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2)',1,[]));end
