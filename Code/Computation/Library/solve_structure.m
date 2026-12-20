function result = solve_structure(model,outdir,nmodes)
                                                                    
                                                                    
                                                                             
                                                                        
                                                                              
if nargin<2, outdir=""; end
if nargin<3, nmodes=6; end
inputHash='not_saved_as_model_json';
if strlength(outdir)>0
    modelPath=fullfile(fileparts(char(outdir)),'model.json');
    if isfile(modelPath)
        canonical=model;
        for c=1:numel(canonical.cases), canonical.cases(c).nodal=num2cell(canonical.cases(c).nodal,2); end
        inputHash=shaBytes(unicode2native(jsonencode(canonical,PrettyPrint=true),'UTF-8'));
        fid=fopen(modelPath,'rb'); raw=fread(fid,Inf,'*uint8');fclose(fid);
        assert(strcmp(inputHash,shaBytes(raw)),'Fresh:Provenance','In-memory model differs from saved input model.');
    end
end
ticRun=tic; xyz=double(model.nodes); nn=size(xyz,1); ne=numel(model.elements);
nc=numel(model.cases); nr=0;
qload=zeros(ne,3,nc);
for c=1:nc
 if isfield(model.cases(c),'element_loads_global_N_m') && ~isempty(model.cases(c).element_loads_global_N_m)
  a=model.cases(c).element_loads_global_N_m; assert(size(a,2)==4 && all(isfinite(a),'all'));
  assert(all(a(:,1)>=1 & a(:,1)<=ne & a(:,1)==fix(a(:,1))));
  for j=1:size(a,1),qload(a(j,1),:,c)=qload(a(j,1),:,c)+a(j,2:4);end
 end
end
beamData=cell(ne,1);ninternal=0;
for ie=1:ne
 e=model.elements(ie);joint=[];if isfield(e,'joint'),joint=e.joint;end
 beamData{ie}=joint_beam(e,xyz(e.n1,:),xyz(e.n2,:),joint);
 ninternal=ninternal+size(beamData{ie}.K,1)-12;
end
nd=6*nn+ninternal;f=zeros(nd,nc);bags=cell(ne,1);
ii=cell(ne,1);jj=ii;kk=ii;mm=ii;extra=6*nn;beamMass=0;
for ie=1:ne
    e=model.elements(ie);b=beamData{ie};naux=size(b.K,1)-12;
    ids=[(6*e.n1-5):(6*e.n1),(6*e.n2-5):(6*e.n2),extra+(1:naux)];extra=extra+naux;
    a=b.TransformGlobalToLocal;
    [i,j]=ndgrid(ids,ids); ii{ie}=i(:); jj{ie}=j(:);
    kg=a'*b.K*a; mg=a'*b.M*a; kk{ie}=kg(:); mm{ie}=mg(:);
    for c=1:nc
        lc=model.cases(c);
        f(ids,c)=f(ids,c)+a'*b.LoadMatrix*reshape(qload(ie,:,c),3,1);
        if gravity_applies(lc,e.group)
            f(ids,c)=f(ids,c)+a'*b.Gravity*lc.gravity_m_s2(:);
        end
    end
    bags{ie}=struct('B',b,'Map',a,'IDs',ids); beamMass=beamMass+b.Mass;
end
k=sparse(vertcat(ii{:}),vertcat(jj{:}),vertcat(kk{:}),nd,nd);
m=sparse(vertcat(ii{:}),vertcat(jj{:}),vertcat(mm{:}),nd,nd);
pointMass=0;
for ip=1:numel(model.point_masses)
    p=model.point_masses(ip); id=(6*p.node-5):(6*p.node);
    inertia=p.inertia_kg_m2(:); assert(numel(inertia)==3 && all(inertia>=0));
    m(id,id)=m(id,id)+diag([repmat(p.mass_kg,3,1);inertia]); pointMass=pointMass+p.mass_kg;
    for c=1:nc
        if gravity_applies(model.cases(c),p.group)
            f(id(1:3),c)=f(id(1:3),c)+p.mass_kg*model.cases(c).gravity_m_s2(:);
        end
    end
end
for c=1:nc
    loads=model.cases(c).nodal;
    if isempty(loads), continue; end
    assert(size(loads,2)==7,'Fresh:Loads','Nodal loads must be N by 7.');
    for j=1:size(loads,1)
        id=(6*loads(j,1)-5):(6*loads(j,1)); f(id,c)=f(id,c)+loads(j,2:7)';
    end
end
                                                                            
parent=(1:nn)';
for j=1:numel(model.rigid_links)
    a=model.rigid_links(j); assert(parent(a.slave)==a.slave && a.slave~=a.master,'Fresh:Rigid','Duplicate/cyclic slave.');
    parent(a.slave)=a.master;
end
roots=zeros(nn,1);
for j=1:nn
    r=j; count=0;
    while parent(r)~=r, r=parent(r); count=count+1; assert(count<=nn,'Fresh:RigidCycle','Cyclic rigid links.'); end
    roots(j)=r;
end
independent=find(parent==(1:nn)'); rootID=zeros(nn,1); rootID(independent)=1:numel(independent);
nbase=6*numel(independent); ninternal=nd-6*nn;
pii=cell(nn+1,1); pjj=pii; pvv=pii;
for j=1:nn
    r=roots(j); d=xyz(j,:)-xyz(r,:); skew=[0,-d(3),d(2);d(3),0,-d(1);-d(2),d(1),0];
    a=[eye(3),-skew;zeros(3),eye(3)];
    ids=6*j-5:6*j; cols=6*rootID(r)-5:6*rootID(r); [ir,jc]=ndgrid(ids,cols);
    pii{j}=ir(:); pjj{j}=jc(:); pvv{j}=a(:);
end
pii{end}=(6*nn+1:nd)'; pjj{end}=(nbase+1:nbase+ninternal)'; pvv{end}=ones(ninternal,1);
p=sparse(vertcat(pii{:}),vertcat(pjj{:}),vertcat(pvv{:}),nd,nbase+ninternal);
fixed=[];
for j=reshape(model.fixed_nodes,1,[])
    assert(j==roots(j),'Fresh:Boundary','Fixed slave nodes are not supported.');
    fixed=[fixed,6*rootID(j)-5:6*rootID(j)];            
end
if isfield(model,'fixed_dofs') && ~isempty(model.fixed_dofs)
    for j=1:size(model.fixed_dofs,1)
        n=model.fixed_dofs(j,1); d=model.fixed_dofs(j,2);
        assert(n==roots(n)); fixed(end+1)=6*rootID(n)-6+d;            
    end
end
fixed=unique(fixed); free=setdiff(1:size(p,2),fixed);
kp=p'*k*p; mp=p'*m*p; fp=p'*f;
                                                                            
                                                                           
free=free(symamd(kp(free,free)));
kr=kp(free,free); mr=mp(free,free);
kr=(kr+kr')/2; mr=(mr+mr')/2;
[cholK,notPD]=chol(kr); assert(notPD==0,'Fresh:Mechanism','Constrained stiffness is not positive definite.');
q=zeros(size(p,2),nc); q(free,:)=cholK\(cholK'\fp(free,:)); u=p*q;
res=kr*q(free,:)-fp(free,:);
staticResidual=vecnorm(res)./max(vecnorm(fp(free,:)),1);
reducedReaction=kp*q-fp;
balance=zeros(nc,4); reactionRows=cell(nc*numel(model.fixed_nodes),1); rn=0;
for c=1:nc
    [appliedF,appliedM]=physicalResultants(model,c,qload,beamData);
    supportF=zeros(1,3); supportM=zeros(1,3);
    for node=reshape(model.fixed_nodes,1,[])
        id=6*rootID(node)-5:6*rootID(node); rf=reducedReaction(id,c)';
        supportF=supportF+rf(1:3); supportM=supportM+cross(xyz(node,:),rf(1:3))+rf(4:6);
        rn=rn+1; reactionRows{rn}={string(model.cases(c).id),node,rf(1),rf(2),rf(3),rf(4),rf(5),rf(6)};
    end
    balance(c,:)=[norm(appliedF+supportF),norm(appliedM+supportM),norm(appliedF),norm(appliedM)];
end
omega=[]; modes=zeros(nd,0); modalResidual=[];
if nmodes>0
    opts=struct('tol',1e-10,'maxit',1500,'v0',ones(numel(free),1));
    [vr,lr,flag]=eigs(kr,mr,min(nmodes,numel(free)-2),'smallestabs',opts);
    assert(flag==0,'Fresh:Modes','Eigenvalue solver did not converge.');
    [lambda,order]=sort(real(diag(lr))); vr=real(vr(:,order)); assert(all(lambda>0));
    for j=1:size(vr,2), vr(:,j)=vr(:,j)/sqrt(vr(:,j)'*mr*vr(:,j)); end
    modalResidual=vecnorm(kr*vr-mr*vr*diag(lambda))./max(vecnorm(kr*vr),eps);
    qp=zeros(size(p,2),size(vr,2)); qp(free,:)=vr; modes=p*qp; omega=sqrt(lambda);
end
                                                                                
endRows=cell(ne*nc*2,1); energy=zeros(nc,7); pos=0; springRows={};springPosition=0;
for ie=1:ne
    e=model.elements(ie);item=bags{ie};jointBeam=item.B;b=jointBeam.Base;general=item.Map*u(item.IDs,:);qe=jointBeam.BeamMap*general;
    for c=1:nc
        fe=b.LoadMatrix*reshape(qload(ie,:,c),3,1);
        if gravity_applies(model.cases(c),e.group), fe=fe+b.Gravity*model.cases(c).gravity_m_s2(:); end
        actions=b.K*qe(:,c)-fe;
        energy(c,1:3)=energy(c,1:3)+.5*[qe(:,c)'*b.Kaxial*qe(:,c),qe(:,c)'*b.Kbending*qe(:,c),qe(:,c)'*b.Ktorsion*qe(:,c)];
        energy(c,4)=energy(c,4)+.5*general(:,c)'*jointBeam.Kspring*general(:,c);
        for sp=1:size(jointBeam.SpringRows,1)
            row=jointBeam.SpringRows(sp,:);en=row(1);axisIndex=row(2);beamRow=row(3);ks=row(4);nodeRow=3+axisIndex+6*(en-1);
            jump=general(beamRow,c)-general(nodeRow,c);springPosition=springPosition+1;
            springRows{springPosition,1}={string(model.cases(c).id),ie,e.parent_id,en,axisIndex,ks,jump,ks*jump};
        end
        for en=1:2
            pos=pos+1; a=actions((en-1)*6+(1:6));
            sigma=abs(a(1))/b.A+e.outer_diameter_m/2*hypot(a(5),a(6))/b.I;
            endRows{pos}={string(model.cases(c).id),ie,e.parent_id,string(e.group),e.panel,en,a(1),a(2),a(3),a(4),a(5),a(6),sigma};
        end
    end
end
energy(:,5)=sum(energy(:,1:4),2);energy(:,6)=.5*sum(u.*(k*u),1)';energy(:,7)=.5*sum(u.*f,1)';
ends=cell2table(vertcat(endRows{:}),'VariableNames',{'Case','Element','Parent','Group','Panel','End','Fx_N','Fy_N','Fz_N','Mx_Nm','My_Nm','Mz_Nm','NominalSigma_Pa'});
dispRows=cell(nc,1);
for c=1:nc
    un=reshape(u(1:6*nn,c),6,[])';
    dispRows{c}=table(repmat(string(model.cases(c).id),nn,1),(1:nn)',xyz(:,1),xyz(:,2),xyz(:,3),un(:,1),un(:,2),un(:,3),un(:,4),un(:,5),un(:,6),...
        'VariableNames',{'Case','Node','X_m','Y_m','Z_m','Ux_m','Uy_m','Uz_m','Rx_rad','Ry_rad','Rz_rad'});
end
displacements=vertcat(dispRows{:});
frequencies=table((1:numel(omega))',omega(:)/(2*pi),modalResidual(:),'VariableNames',{'Mode','Frequency_Hz','Residual'});
caseIDs=string({model.cases.id})';
energyTable=array2table(energy,'VariableNames',{'Axial_J','Bending_J','Torsion_J','JointSpring_J','SumElement_J','Global_J','HalfWork_J'});
energyTable=addvars(energyTable,caseIDs,'Before',1,'NewVariableNames','Case');
reactionTable=cell2table(vertcat(reactionRows{:}),'VariableNames',{'Case','Node','RFx_N','RFy_N','RFz_N','RMx_Nm','RMy_Nm','RMz_Nm'});
balanceTable=array2table(balance,'VariableNames',{'ForceClosure_N','MomentClosure_Nm','AppliedForceNorm_N','AppliedMomentNorm_Nm'});
balanceTable=addvars(balanceTable,caseIDs,'Before',1,'NewVariableNames','Case');
audit=struct('schema_version','eb14-explicit-joint-rotations','nodes',nn,'elements',ne,'dofs_before_constraints',nd,...
    'model_sha256',inputHash,...
    'dofs_after_constraints',numel(free),'beam_mass_kg',beamMass,'point_mass_kg',pointMass,...
    'total_mass_kg',beamMass+pointMass,'max_static_relative_residual',max(staticResidual),...
    'max_energy_relative_closure',max(abs(energy(:,5)-energy(:,7))./max(abs(energy(:,7)),1)),...
    'max_modal_relative_residual',max([0,modalResidual]),'elapsed_s',toc(ticRun),...
    'max_force_closure_N',max(balance(:,1)),'max_moment_closure_Nm',max(balance(:,2)),...
    'quadrature_points',3,'source_model','Declared geometry and beam interpolation with independently stored connection scenarios','safety_status','not_assessed',...
    'stiffness_symmetry_relative',norm(k-k','fro')/max(norm(k,'fro'),1),'constrained_cholesky_passed',notPD==0,...
    'mass_scope','Full consistent mass with explicitly retained beam-end rotations; no Guyan mass condensation');
assert(audit.max_static_relative_residual<1e-6,'Fresh:Equilibrium','Equilibrium residual too high.');
assert(audit.max_energy_relative_closure<1e-6,'Fresh:Energy','Energy closure too high.');
result=struct('Displacements',displacements,'Frequencies',frequencies,'EndActions',ends,'Energy',energyTable,...
    'Reactions',reactionTable,'Balance',balanceTable,...
    'Audit',audit,'U',u(1:6*nn,:),'Modes',modes(1:6*nn,:),'FullU',u,...
    'FullModes',modes,'ReducedReactions',reducedReaction,'IndependentNodes',independent);
if isempty(springRows),result.JointActions=table('Size',[0 8],'VariableTypes',{'string','double','double','double','double','double','double','double'},...
 'VariableNames',{'Case','Element','Parent','End','LocalRotationAxis','Stiffness_Nm_rad','BeamMinusNodeRotation_rad','SpringMomentOnBeamCoordinate_Nm'});else,result.JointActions=cell2table(vertcat(springRows{:}),...
 'VariableNames',{'Case','Element','Parent','End','LocalRotationAxis','Stiffness_Nm_rad','BeamMinusNodeRotation_rad','SpringMomentOnBeamCoordinate_Nm'});end
result.SystemCache=struct('k',k,'m',m,'p',p,'free',free,'cholK',cholK,'f',f,'bags',{bags},'roots',roots,'rootID',rootID,'nn',nn,'nd',nd,'kr',kr,'mr',mr,'qload',qload);
if strlength(outdir)>0
    if ~isfolder(outdir), mkdir(outdir); end
    writetable(displacements,fullfile(outdir,'static_displacements.csv'));
    writetable(frequencies,fullfile(outdir,'modal_frequencies.csv'));
    writetable(ends,fullfile(outdir,'element_end_actions.csv'));
    if ~isempty(result.JointActions),writetable(result.JointActions,fullfile(outdir,'joint_spring_actions.csv'));end
    writetable(energyTable,fullfile(outdir,'case_energy.csv'));
    writetable(reactionTable,fullfile(outdir,'support_reactions.csv'));
    writetable(balanceTable,fullfile(outdir,'global_balance.csv'));
    modeRows=cell(numel(omega),1);
    for j=1:numel(omega)
        uv=reshape(modes(1:6*nn,j),6,[])';
        modeRows{j}=table(repmat(j,nn,1),(1:nn)',uv(:,1),uv(:,2),uv(:,3),uv(:,4),uv(:,5),uv(:,6),...
            'VariableNames',{'Mode','Node','Ux','Uy','Uz','Rx','Ry','Rz'});
    end
    if ~isempty(modeRows), writetable(vertcat(modeRows{:}),fullfile(outdir,'modal_shapes.csv')); end
    fid=fopen(fullfile(outdir,'metadata.json'),'w'); cleanup=onCleanup(@()fclose(fid));
    fprintf(fid,'%s',jsonencode(audit,PrettyPrint=true)); clear cleanup;
    save(fullfile(outdir,'joint_result.mat'),'result','-v7.3');
end
end

function yes=gravity_applies(lc,group)
groups=string(lc.gravity_groups); yes=any(groups=="all") || any(groups==string(group));
end

function value=shaBytes(bytes)
md=java.security.MessageDigest.getInstance('SHA-256'); md.update(uint8(bytes(:)));
value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end

function [force,moment]=physicalResultants(model,c,qload,beamData)
                                                                       
                                                                        
                                        
force=zeros(1,3);moment=zeros(1,3);lc=model.cases(c);
for ie=1:numel(model.elements)
 e=model.elements(ie);b=beamData{ie};q=reshape(qload(ie,:,c),1,3);
 if gravity_applies(lc,e.group),q=q+e.density_kg_m3*e.gravity_mass_factor*b.A*lc.gravity_m_s2(:)';end
 f=q*b.L;mid=(model.nodes(e.n1,:)+model.nodes(e.n2,:))/2;force=force+f;moment=moment+cross(mid,f);
end
for j=1:numel(model.point_masses)
 p=model.point_masses(j);if gravity_applies(lc,p.group),f=p.mass_kg*lc.gravity_m_s2(:)';force=force+f;moment=moment+cross(model.nodes(p.node,:),f);end
end
for j=1:size(lc.nodal,1)
 a=lc.nodal(j,:);force=force+a(2:4);moment=moment+cross(model.nodes(a(1),:),a(2:4))+a(5:7);
end
end
