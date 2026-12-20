function [continuous,check]=continuous_envelopes(model,result,outdir)
                                                                         
                                                                                
ne=numel(model.elements);nc=numel(model.cases);
actions=reshape(result.EndActions{:,{'Fx_N','Fy_N','Fz_N','Mx_Nm','My_Nm','Mz_Nm'}}',6,2,nc,ne);
caseNames=string({model.cases.id});ci=find(startsWith(caseNames,'CUT_ULS_')|startsWith(caseNames,'ULS_')|startsWith(caseNames,'HUBSRC_'));
nu=numel(ci);numeric=zeros(ne*nu,15);groups=string({model.elements.group})';
gacc=reshape([model.cases(ci).gravity_m_s2],3,[])';uniqueGroups=unique(groups);enabled=false(numel(uniqueGroups),nu);
for ig=1:numel(uniqueGroups)
 for c=1:nu,gg=string(model.cases(ci(c)).gravity_groups);enabled(ig,c)=any(gg=="all")||any(gg==uniqueGroups(ig));end
end
stations=linspace(0,1,65);maxSampleDeficit=0;maxEndClosure=0;
for ie=1:ne
 e=model.elements(ie);beam=beam_element(e,model.nodes(e.n1,:),model.nodes(e.n2,:));L=beam.L;
 p=reshape(actions(:,1,ci,ie),6,[])';other=reshape(actions(:,2,ci,ie),6,[])';
 ig=find(uniqueGroups==groups(ie));force=zeros(nu,3);
                                                                   
 active=find(enabled(ig,:));for c=active,force(c,:)=(e.density_kg_m3*e.gravity_mass_factor*beam.A*beam.R*gacc(c,:)')';end
 q=reshape(result.SystemCache.qload(ie,:,ci),3,[])';
 for c=1:nu,force(c,:)=force(c,:)+(beam.R*q(c,:)')';end
 N=[-p(:,1),-force(:,1)*L];My=[-p(:,5),-p(:,3)*L,-force(:,3)*L^2/2];Mz=[-p(:,6),p(:,2)*L,force(:,2)*L^2/2];
 a=N/beam.A;b=My*e.outer_diameter_m/2/beam.I;d=Mz*e.outer_diameter_m/2/beam.I;
 endpoint=max([abs(a(:,1))+hypot(b(:,1),d(:,1)),abs(sum(a,2))+hypot(sum(b,2),sum(d,2))],[],2);
 sample=abs(a(:,2)*stations+a(:,1))+hypot((b(:,3)*stations+b(:,2)).*stations+b(:,1),(d(:,3)*stations+d(:,2)).*stations+d(:,1));
 sampleMax=max(sample,[],2);peak=zeros(nu,1);fraction=peak;
 for c=1:nu
  aa=a(c,:);bb=b(c,:);dd=d(c,:);scale=max(abs([aa,bb,dd]));if scale==0,scale=1;end
  an=aa/scale;bn=bb/scale;dn=dd/scale;
  polynomial=conv(bn,bn)+conv(dn,dn);derivative=(1:4).*polynomial(2:5);candidate=[0,1];
  if abs(an(2))>1e-15,candidate(end+1)=-an(1)/an(2);end
  candidate=[candidate,realRoots(polynomial)];            
  if abs(an(2))<1e-15,candidate=[candidate,realRoots(derivative)];            
  else
   stationary=conv(derivative,derivative);stationary(1:5)=stationary(1:5)-4*an(2)^2*polynomial;
   candidate=[candidate,realRoots(stationary)];            
  end
  candidate=unique(candidate(candidate>=0&candidate<=1));
  values=abs(aa(2)*candidate+aa(1))+hypot((bb(3)*candidate+bb(2)).*candidate+bb(1),(dd(3)*candidate+dd(2)).*candidate+dd(1));
  [peak(c),ix]=max(values);fraction(c)=candidate(ix);
 end
 maxSampleDeficit=max(maxSampleDeficit,max(sampleMax-peak));
 recovered=[sum(N,2),-p(:,2)-force(:,2)*L,-p(:,3)-force(:,3)*L,-p(:,4),sum(My,2),sum(Mz,2)];
 maxEndClosure=max(maxEndClosure,max(abs(recovered-other)./(1+abs(other)),[],'all'));
 ix=(ie-1)*nu+(1:nu);
 numeric(ix,:)=[repmat([ie,e.parent_id,e.panel],nu,1),peak,fraction,endpoint,peak-endpoint,...
  min([N(:,1),sum(N,2)],[],2),max([N(:,1),sum(N,2)],[],2),...
  max(abs([-p(:,2),-p(:,2)-force(:,2)*L]),[],2),max(abs([-p(:,3),-p(:,3)-force(:,3)*L]),[],2),abs(p(:,4)),...
  quadraticMax(My),quadraticMax(Mz),sampleMax];
end
names={'Element','Parent','Panel','ContinuousPeakNominalSigma_Pa','PeakFractionFromI','EndOnlyPeakNominalSigma_Pa','InteriorIncrease_Pa',...
 'Nmin_N','Nmax_N','AbsVyMax_N','AbsVzMax_N','AbsTMax_Nm','AbsMyMax_Nm','AbsMzMax_Nm','Sample65Peak_Pa'};
continuous=array2table(numeric,'VariableNames',names);
continuous=addvars(continuous,repmat(caseNames(ci)',ne,1),'Before',1,'NewVariableNames','Case');
continuous=addvars(continuous,repelem(groups,nu),'Before','Panel','NewVariableNames','Group');
assert(maxSampleDeficit<1e-3,'Fresh:StressRecovery','Continuous extremum missed a sampled point.');
check=struct('max_sample65_exceeds_continuous_Pa',maxSampleDeficit,'max_end_equilibrium_scaled_difference',maxEndClosure,...
 'elements_checked',ne,'cut_cases',nu,'method','Same equilibrium polynomials and stationary roots; case-vectorized fixed operations and 65-station check',...
 'scope','Elastic member forces under prescribed uniform body loads with rotational joint springs; no local shell or connection stress');
if strlength(outdir)>0
 if ~isfolder(outdir),mkdir(outdir);end
 writetable(continuous,fullfile(outdir,'element_continuous_CUT_envelopes.csv'));
end
end
function r=realRoots(c)
while numel(c)>1&&abs(c(end))<1e-14*max(abs(c)),c(end)=[];end
if numel(c)<=1||max(abs(c))==0,r=[];return;end
z=roots(fliplr(c));r=real(z(abs(imag(z))<1e-8))';
end
function value=quadraticMax(c)
value=max(abs([c(:,1),sum(c,2)]),[],2);active=abs(c(:,3))>eps;x=zeros(size(value));x(active)=-c(active,2)./(2*c(active,3));
active=active&x>=0&x<=1;xx=x(active);candidate=(c(active,3).*xx+c(active,2)).*xx+c(active,1);value(active)=max(value(active),abs(candidate));
end
