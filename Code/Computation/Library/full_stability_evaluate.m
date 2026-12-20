function [summary,detail] = full_stability_evaluate(cache,result,caseIDs,options)
                                                       
                                                                         
                                                                         
                                                                          
if nargin<3||isempty(caseIDs),caseIDs=string({cache.model.cases.id});end
if nargin<4,options=struct;end
options=defaults(options,'n_modes',3,'compute_second_order',false,'include_rigid_curvature',true,...
    'eigen_tolerance',1e-9,'eigen_max_iterations',700,'store_modes',false,'compute_locality',false);
assert(isequal(options.include_rigid_curvature,true),'Computation:UnsupportedRigidCurvature','Only the complete declared rigid-curvature operator is supported.');
timer=tic;allCases=string({cache.model.cases.id});caseIDs=string(caseIDs);
[found,indices]=ismember(caseIDs,allCases);assert(all(found),'Computation:Cases','Unknown load case.');
assert(size(result.FullU,1)==cache.nd&&size(result.FullU,2)==numel(allCases),'Computation:Result','FullU shape is incompatible.');
rows=cell(numel(indices),1);details=cell(numel(indices),1);
indexTimer=tic;actionIndex=end_action_index(result.EndActions,allCases,cache.ne);indexElapsed=toc(indexTimer);
perm=cache.EigenPermutation;R=cache.EigenChol;
for ic=1:numel(indices)
    ct=tic;c=indices(ic);id=allCases(c);u=result.FullU(:,c);
    residual=cache.T'*(cache.k*u-cache.f(:,c));linearResidual=norm(residual)/max(norm(cache.T'*cache.f(:,c)),1);
    assert(linearResidual<1e-5,'Computation:Result','Saved response is not in equilibrium with cache loads.');
    a=result.EndActions(actionIndex.Rows{c},:);
    assert(height(a)==2*cache.ne,'Computation:Result','Require two end actions per FE and case.');
    assert(isequal(a.Element,repelem((1:cache.ne)',2,1)),'Computation:Result','Element end action mapping is incomplete.');
    ni=-a.Fx_N(1:2:end);nj=a.Fx_N(2:2:end);
    [H,rigid]=full_stress_operator(cache.model,result,cache,id,a);g=-H;
    n=size(cache.kr,1);nm=min(options.n_modes,n-1);
    gp=g(perm,perm);op=@(x) -(R'\(gp*(R\x)));
    if n<=80
        [v,d]=eig(full(op(eye(n))),'vector');[mu,ix]=sort(real(d),'descend');v=real(v(:,ix(1:nm)));mu=mu(1:nm);flag=0;
    else
        eigOptions=struct('isreal',true,'issym',true,'tol',options.eigen_tolerance,...
            'maxit',options.eigen_max_iterations,'p',min(n,max(24,2*nm+8)),'v0',sin((1:n)'));
        [v,d,flag]=eigs(op,n,nm,'largestreal',eigOptions);[mu,ix]=sort(real(diag(d)),'descend');v=real(v(:,ix));
    end
    assert(flag==0,'Computation:BucklingConvergence','Buckling eigensolver failed for %s.',id);
    positive=mu>1e-12;alpha=inf(size(mu));alpha(positive)=1./mu(positive);
    modes=zeros(n,size(v,2));modes(perm,:)=R\v;eigenResidual=zeros(nm,1);
    for j=1:nm
        if positive(j),eigenResidual(j)=norm(cache.kr*modes(:,j)+alpha(j)*g*modes(:,j))/max(norm(cache.kr*modes(:,j)),eps);end
    end
    alpha1=alpha(1);assert(max(eigenResidual)<1e-5,'Computation:BucklingResidual','Eigenvalue residual too high.');
    positiveTangent=mu(1)<1;bound=Inf;if positiveTangent,bound=1/(1-mu(1));end
    hubAmplification=NaN;cutAmplification=NaN;secondResidual=NaN;
    if options.compute_second_order && positiveTangent
        kt=cache.kr+g;kt=(kt+kt')/2;[rt,pd]=chol(kt(perm,perm));assert(pd==0,'Computation:Tangent','Positive spectral screen but tangent failed Cholesky.');
        f=cache.T'*cache.f(:,c);q2=zeros(size(f));q2(perm)=rt\(rt'\f(perm));u2=cache.T*q2;
        secondResidual=norm(kt*q2-f)/max(norm(f),1);
        if isfield(cache.model,'key_nodes')
            hubAmplification=translationRatio(u2,u,cache.model.key_nodes.hub);
            cutAmplification=translationRatio(u2,u,cache.model.key_nodes.cut);
        end
    else,u2=[];end
    dominantParent=NaN;concentration=NaN;effectiveParents=NaN;locality="NOT_REQUESTED";
    if options.compute_locality
        firstMode=cache.T*modes(:,1);memberIDs=unique([cache.model.elements.parent_id]);energies=zeros(numel(memberIDs),1);
        for ie=1:cache.ne
            item=cache.bags{ie};ve=item.Map*firstMode(item.IDs);j=find(memberIDs==cache.model.elements(ie).parent_id);
            energies(j)=energies(j)+max(0,ve'*item.B.K*ve);
        end
        shares=energies/max(sum(energies),eps);[concentration,dominant]=max(shares);dominantParent=memberIDs(dominant);
        effectiveParents=1/max(sum(shares.^2),eps);locality="DISTRIBUTED_OR_MIXED";
        if concentration>.5,locality="SINGLE_MEMBER_CONCENTRATED";end
    end
    rows{ic}=table(id,alpha1,alpha1,10/alpha1,mu(1),max(eigenResidual),positiveTangent,bound,...
        hubAmplification,cutAmplification,secondResidual,linearResidual,norm(rigid,'fro'),toc(ct),...
        dominantParent,concentration,effectiveParents,locality,...
        "FULL_BEAM_HESSIAN_ELASTIC_SCREEN_ONLY","NOT_EVALUATED","NOT_EVALUATED",...
        'VariableNames',{'Case','AlphaCritical','EtaMin','LinearityDemand_10_over_eta','InverseCriticalFactor','MaxEigenResidual',...
        'UnitLoadTangentPositive','EnergyNormAmplificationBound','HubTranslationAmplification',...
        'CutTranslationAmplification','FrozenStressSecondOrderResidual','LinearEquilibriumResidual',...
        'RigidCurvatureFrobenius','Evaluation_s','ModeDominantParent','ModeMaxParentElasticEnergyFraction',...
        'ModeEffectiveParticipatingParents','ModeEnergyConcentration','Scope','Full3DNonlinearStability','GBMemberStability'});
    dd=struct('Case',id,'Alpha',alpha,'InverseAlpha',mu,'EigenResidual',eigenResidual,...
        'CompressiveElementCount',sum(min(ni,nj)<0),'TensileElementCount',sum(max(ni,nj)>0));
    if options.store_modes,dd.PhysicalModes=cache.T*modes;dd.FrozenStressSecondOrderU=u2;end
    details{ic}=dd;
end
summary=vertcat(rows{:});detail=struct('cases',{details},'elapsed_s',toc(timer),'options',options,'scope',cache.Scope,'EndActionIndexPreparation_s',indexElapsed);
end
function o=defaults(o,varargin)
for i=1:2:numel(varargin),if ~isfield(o,varargin{i}),o.(varargin{i})=varargin{i+1};end,end
end
function ratio=translationRatio(second,first,node)
ids=6*node-5:6*node-3;a=norm(first(ids));ratio=NaN;if a>1e-12,ratio=norm(second(ids))/a;end
end
