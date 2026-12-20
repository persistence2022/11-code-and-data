function out=fatigue_evaluate(model,result,ctx,outdir)
                                                      
                                                                                
                                                                              
if nargin<3||isempty(ctx),ctx=fatigue_context();end
if nargin<4,outdir='';end
validateCases(model,ctx);
groups=string(ctx.group_ids(:));caseIDs=string(ctx.case_ids(:));
E=result.EndActions; E.Case=string(E.Case);E.Group=string(E.Group);
keep=ismember(E.Group,groups);
base=sortrows(E(keep&E.Case==caseIDs(1),:),{'Element','End'});
assert(~isempty(base)&&height(base)==2*sum(ismember(string({model.elements.group}),groups)));
ne=height(base); a=zeros(ne,3);b=a;c=a;tau=a;D=zeros(ne,1);t=D;nodes=D;
for i=1:ne
    el=model.elements(base.Element(i));D(i)=el.outer_diameter_m;t(i)=el.thickness_m;
    if base.End(i)==1,nodes(i)=el.n1;else,nodes(i)=el.n2;end
end
area=pi*(D.^2-(D-2*t).^2)/4;inertia=pi*(D.^4-(D-2*t).^4)/64;
radius=D/2;signs=2*base.End-3;                                             
for j=1:3
    Q=sortrows(E(keep&E.Case==caseIDs(j),:),{'Element','End'});
    assert(isequal(Q.Element,base.Element)&&isequal(Q.End,base.End)&&isequal(Q.Parent,base.Parent));
    a(:,j)=signs.*Q.Fx_N./area;
    b(:,j)=-signs.*Q.Mz_Nm.*radius./inertia;
    c(:,j)=signs.*Q.My_Nm.*radius./inertia;
    tau(:,j)=signs.*Q.Mx_Nm.*radius./(2*inertia);
end
assert(all(isfinite([a,b,c,tau]),'all'));
                                                                            
                                                           
k=abs(a)+hypot(b,c);theta=atan2(c,b)+pi*(a<0);
signedPeak=a+b.*cos(theta)+c.*sin(theta);
assert(max(abs(abs(signedPeak)-k),[],'all')<1e-10*max(1,max(k,[],'all')));
specs={ctx.spectra.My,ctx.spectra.My,ctx.spectra.Mz};
refFAT=repmat(ctx.reference_FAT_brace_crossbar_MPa,ne,1);
refFAT(base.Group==groups(1))=ctx.reference_FAT_leg_MPa;
thick=max(1,(t/ctx.thickness_sensitivity_reference_m).^ctx.thickness_sensitivity_exponent);
required=zeros(ne,3);damage90=required;damageReference=required;shearDEL5=required;
for j=1:3
    required(:,j)=k(:,j)/1e6*specs{j}.required_load_FAT_Nm;
    damage90(:,j)=fatigue_damage(k(:,j)/1e6/ctx.reference_FAT_common_MPa,specs{j}.normal);
    damageReference(:,j)=fatigue_damage(k(:,j)/1e6./refFAT,specs{j}.normal);
    shearDEL5(:,j)=abs(tau(:,j))/1e6*specs{j}.load_DEL5_Nm;
end
combined=zeros(ne,2);combinedDamage90=combined;combinedDamageReference=combined;
combinedDamageReferenceThickness=combined;
for j=1:2
    combined(:,j)=requiredCombined(k(:,j)/1e6,k(:,3)/1e6,ctx);
    combinedDamage90(:,j)=damage90(:,j)+damage90(:,3);
    combinedDamageReference(:,j)=damageReference(:,j)+damageReference(:,3);
    combinedDamageReferenceThickness(:,j)=...
        fatigue_damage(thick.*k(:,j)/1e6./refFAT,ctx.spectra.My.normal)+...
        fatigue_damage(thick.*k(:,3)/1e6./refFAT,ctx.spectra.Mz.normal);
end
[combinedMax,orientation]=max(combined,[],2);
parents=unique(base.Parent);memberRows=cell(numel(parents),1);channelRows=cell(numel(parents)*3,1);pos=0;
for ip=1:numel(parents)
    ix=find(base.Parent==parents(ip));group=base.Group(ix(1));panel=base.Panel(ix(1));
    [v,j]=max(combinedMax(ix));ctrl=ix(j);ori=orientation(ctrl);
    [dref,dr]=max(combinedDamageReference(ix,:),[],'all','linear');[dri,dro]=ind2sub([numel(ix),2],dr);drc=ix(dri);
    [d90,d9]=max(combinedDamage90(ix,:),[],'all','linear');[d9i,d9o]=ind2sub([numel(ix),2],d9);d9c=ix(d9i);
    memberRows{ip}=table(parents(ip),group,panel,v,v*thick(ctrl),base.Element(ctrl),base.End(ctrl),nodes(ctrl),caseIDs(ori),...
        refFAT(ctrl),dref,base.Element(drc),base.End(drc),caseIDs(dro),d90,base.Element(d9c),base.End(d9c),caseIDs(d9o),...
        max(combinedDamageReferenceThickness(ix,:),[],'all'),...
        'VariableNames',{'Parent','Group','Panel','CombinedRequiredFAT_MPa','CombinedRequiredFAT_Thickness025_MPa',...
        'ControlElement','ControlEnd','ControlNode','MyDirection','ReferenceFAT_MPa','ReferenceCombinedDamage',...
        'ReferenceDamageControlElement','ReferenceDamageControlEnd','ReferenceDamageMyDirection','FAT90CombinedDamage',...
        'FAT90ControlElement','FAT90ControlEnd','FAT90MyDirection','ReferenceCombinedDamage_Thickness025'});
    for jc=1:3
        [v,j]=max(required(ix,jc));q=ix(j);[sv,sj]=max(shearDEL5(ix,jc));sc=ix(sj);pos=pos+1;
        el=model.elements(base.Element(q));ex=model.nodes(el.n2,:)-model.nodes(el.n1,:);ex=ex/norm(ex);
        ey=reshape(el.local_y,1,3);ey=ey-dot(ey,ex)*ex;ey=ey/norm(ey);ez=cross(ex,ey);
        point=model.nodes(nodes(q),:)+radius(q)*(cos(theta(q,jc))*ey+sin(theta(q,jc))*ez);
        channelRows{pos}=table(parents(ip),group,panel,caseIDs(jc),v,v*thick(q),base.Element(q),base.End(q),nodes(q),...
            theta(q,jc)*180/pi,point(1),point(2),point(3),signedPeak(q,jc),a(q,jc),b(q,jc),c(q,jc),...
            damage90(q,jc),refFAT(q),damageReference(q,jc),sv,base.Element(sc),base.End(sc),tau(sc,jc),...
            'VariableNames',{'Parent','Group','Panel','Case','RequiredFAT_MPa','RequiredFAT_Thickness025_MPa',...
            'ControlElement','ControlEnd','ControlNode','Theta_deg','MaterialPoint_x_m','MaterialPoint_y_m','MaterialPoint_z_m','SignedNormalTransfer_Pa_per_Nm',...
            'Normal_a','Normal_b','Normal_c','FAT90Damage','ReferenceFAT_MPa','ReferenceDamage',...
            'LocalTorsionShear_DEL5_MPa','ShearControlElement','ShearControlEnd','SignedShearTransfer_Pa_per_Nm'});
    end
end
member=vertcat(memberRows{:});channel=vertcat(channelRows{:});
groupCombined=zeros(3,1);groupNormal=zeros(3,3);groupShear=zeros(3,3);groupRef=zeros(3,1);groupControls=zeros(3,1);
for g=1:3
    ix=find(member.Group==groups(g));if isempty(ix),continue;end
    [groupCombined(g),j]=max(member.CombinedRequiredFAT_MPa(ix));groupControls(g)=member.Parent(ix(j));
    groupRef(g)=max(member.ReferenceCombinedDamage(ix));
    for jc=1:3
        Q=channel(channel.Group==groups(g)&channel.Case==caseIDs(jc),:);
        groupNormal(g,jc)=max(Q.RequiredFAT_MPa);groupShear(g,jc)=max(Q.LocalTorsionShear_DEL5_MPa);
    end
end
out=struct('GroupIDs',groups,'CaseIDs',caseIDs,'ConservativeSumRequiredFAT_MPa',groupCombined,...
    'ConservativeSumControlParent',groupControls,'NormalRequiredFAT_MPa',groupNormal,...
    'TorsionShearDEL5_MPa',groupShear,'ReferenceCombinedDamage',groupRef,...
    'NormalRequiredFAT_Max_MPa',max(groupNormal,[],'all'),'DamageTarget',ctx.damage_target,...
    'LifeYears',ctx.life_years,'MarkovSHA256',ctx.source_sha256,...
    'FullFatigueQualification','NOT_EVALUATED','MemberCombined',member,'MemberChannels',channel);
if strlength(string(outdir))>0
    if ~isfolder(outdir),mkdir(outdir);end
    writetable(member,fullfile(outdir,'member_combined_required_FAT.csv'));
    writetable(channel,fullfile(outdir,'member_channel_demand.csv'));
    influence=table(base.Element,base.Parent,base.Group,base.Panel,base.End,nodes,model.nodes(nodes,1),model.nodes(nodes,2),...
        model.nodes(nodes,3),D,t,'VariableNames',{'Element','Parent','Group','Panel','End','Node','x_m','y_m','z_m','D_m','t_m'});
    for jc=1:3
        suffix=char(caseIDs(jc));influence.(['a_' suffix])=a(:,jc);influence.(['b_' suffix])=b(:,jc);
        influence.(['c_' suffix])=c(:,jc);influence.(['tauT_' suffix])=tau(:,jc);
    end
    writetable(influence,fullfile(outdir,'signed_material_point_influence.csv'));
                                                                              
                                                                               
    angle=(0:ctx.material_point_circle_samples_for_combined_diagnostic-1)*2*pi/ctx.material_point_circle_samples_for_combined_diagnostic;
    diagnostic=zeros(ne,2);
    for jc=1:2
        sm=abs(a(:,jc)+b(:,jc)*cos(angle)+c(:,jc)*sin(angle))/1e6/ctx.reference_FAT_common_MPa;
        st=abs(a(:,3)+b(:,3)*cos(angle)+c(:,3)*sin(angle))/1e6/ctx.reference_FAT_common_MPa;
        diagnostic(:,jc)=max(fatigue_damage(sm,ctx.spectra.My.normal)+fatigue_damage(st,ctx.spectra.Mz.normal),[],2);
    end
    violation=max(diagnostic-combinedDamage90,[],'all');
    assert(violation<=1e-10*max(1,max(combinedDamage90,[],'all')),'Computation:FatigueBound','Fixed-point diagnostic exceeds conservative upper bound.');
    check=table(base.Element,base.End,diagnostic(:,1),combinedDamage90(:,1),diagnostic(:,2),combinedDamage90(:,2),...
        'VariableNames',{'Element','End','SamePoint72_My000_D90','SpatialBound_My000_D90','SamePoint72_My045_D90','SpatialBound_My045_D90'});
    writetable(check,fullfile(outdir,'combined_spatial_bound_check.csv'));
    summary=rmfield(out,{'MemberCombined','MemberChannels'});summary.FixedPointBoundMaxExcess=violation;
    summary.Method='Nominal normal-stress IIW-family demand; separate lifetime channels; spatial upper-bound additive scenario';
    fid=fopen(fullfile(outdir,'fatigue_summary.json'),'w');fprintf(fid,'%s',jsonencode(summary,PrettyPrint=true));fclose(fid);
end
end

function F=requiredCombined(kMy,kMz,ctx)
lo=zeros(size(kMy));hi=kMy*ctx.spectra.My.required_load_FAT_Nm+kMz*ctx.spectra.Mz.required_load_FAT_Nm;
zero=hi==0;hi(zero)=1;
for it=1:60
    mid=(lo+hi)/2;
    D=fatigue_damage(kMy./mid,ctx.spectra.My.normal)+fatigue_damage(kMz./mid,ctx.spectra.Mz.normal);
    fail=D>ctx.damage_target;lo(fail)=mid(fail);hi(~fail)=mid(~fail);
end
F=hi;F(zero)=0;
end

function validateCases(model,ctx)
expected=fatigue_unit_cases(model);
assert(abs(model.nodes(model.key_nodes.cut,3)-ctx.interface_height_m)<1e-9);
for j=1:3
    ix=find(strcmp({model.cases.id},expected(j).id));assert(numel(ix)==1,'Computation:FatigueCases','Missing/duplicate unit fatigue case.');
    q=model.cases(ix);
    assert(norm(q.gravity_m_s2)==0&&isequal(size(q.nodal),[1,7])&&max(abs(q.nodal-expected(j).nodal))<1e-12);
    if isfield(q,'element_loads_global_N_m'),assert(isempty(q.element_loads_global_N_m)||all(q.element_loads_global_N_m(:,2:4)==0,'all'));end
end
end
