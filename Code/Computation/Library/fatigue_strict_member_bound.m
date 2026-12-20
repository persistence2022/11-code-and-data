function strict=fatigue_strict_member_bound(endpoint,ctx)
                                                                           
                                                                              
if nargin<2||isempty(ctx),ctx=fatigue_context();end
C=endpoint.MemberChannels;C.Case=string(C.Case);C.Group=string(C.Group);
old=endpoint.MemberCombined;groups=string(endpoint.GroupIDs(:));ids=string(endpoint.CaseIDs(:));
parents=unique(C.Parent);rows=cell(numel(parents),1);
for ip=1:numel(parents)
    Q=C(C.Parent==parents(ip),:);assert(height(Q)==3);
    [found,order]=ismember(ids,Q.Case);assert(all(found));Q=Q(order,:);
    km=Q.RequiredFAT_MPa(1:2)/ctx.spectra.My.required_load_FAT_Nm;
    kt=Q.RequiredFAT_MPa(3)/ctx.spectra.Mz.required_load_FAT_Nm;
    value=zeros(2,1);dref=value;d90=value;thickness=max([1;Q.RequiredFAT_Thickness025_MPa./max(Q.RequiredFAT_MPa,realmin)]);
    for j=1:2
        lo=0;hi=Q.RequiredFAT_MPa(j)+Q.RequiredFAT_MPa(3);
        if hi>0
            for it=1:60
                mid=(lo+hi)/2;
                D=fatigue_damage(km(j)/mid,ctx.spectra.My.normal)+fatigue_damage(kt/mid,ctx.spectra.Mz.normal);
                if D>ctx.damage_target,lo=mid;else,hi=mid;end
            end
        end
        value(j)=hi;
        dref(j)=fatigue_damage(km(j)/Q.ReferenceFAT_MPa(j),ctx.spectra.My.normal)+fatigue_damage(kt/Q.ReferenceFAT_MPa(3),ctx.spectra.Mz.normal);
        d90(j)=fatigue_damage(km(j)/ctx.reference_FAT_common_MPa,ctx.spectra.My.normal)+fatigue_damage(kt/ctx.reference_FAT_common_MPa,ctx.spectra.Mz.normal);
    end
    [F,j]=max(value);oldF=old.CombinedRequiredFAT_MPa(old.Parent==parents(ip));assert(isscalar(oldF));
    assert(F>=oldF-1e-8,'Computation:FatigueBound','Whole-member bound cannot be below sampled section envelope.');
    rows{ip}=table(parents(ip),Q.Group(1),Q.Panel(1),F,F*thickness,oldF,F-oldF,ids(j),...
        Q.ControlElement(j),Q.ControlEnd(j),Q.ControlNode(j),Q.Theta_deg(j),...
        Q.ControlElement(3),Q.ControlEnd(3),Q.ControlNode(3),Q.Theta_deg(3),...
        Q.ReferenceFAT_MPa(1),max(dref),max(d90),...
        'VariableNames',{'Parent','Group','Panel','CombinedRequiredFAT_MPa','CombinedRequiredFAT_Thickness025_MPa',...
        'EndSampledRequiredFAT_MPa','SpatialBoundIncrease_MPa','MyDirection',...
        'MyControlElement','MyControlEnd','MyControlNode','MyTheta_deg','MzControlElement','MzControlEnd','MzControlNode','MzTheta_deg',...
        'ReferenceFAT_MPa','ReferenceCombinedDamage','FAT90CombinedDamage'});
end
members=vertcat(rows{:});fat=zeros(3,1);parent=fat;ref=fat;
for g=1:3
    ix=find(members.Group==groups(g));if isempty(ix),continue;end;[fat(g),j]=max(members.CombinedRequiredFAT_MPa(ix));parent(g)=members.Parent(ix(j));
    ref(g)=max(members.ReferenceCombinedDamage(ix));
end
strict=struct('EnvelopeDefinition','WHOLE_PHYSICAL_MEMBER_SEPARATE_CHANNEL_SPATIAL_UPPER_BOUND',...
    'GroupIDs',groups,'ConservativeSumRequiredFAT_MPa',fat,'ConservativeSumControlParent',parent,...
    'ReferenceCombinedDamage',ref,'EndSampledConservativeSumRequiredFAT_MPa',endpoint.ConservativeSumRequiredFAT_MPa,...
    'MemberCombined',members,'FullFatigueQualification','NOT_EVALUATED');
end
