function out=fatigue_fullmember_bound(endpoint,ctx)
                                                                              
                                                                            
if nargin<2||isempty(ctx),ctx=fatigue_context();end
s=fatigue_strict_member_bound(endpoint,ctx);out=endpoint;
out.EndSampledConservativeSumRequiredFAT_MPa=endpoint.ConservativeSumRequiredFAT_MPa;
out.EndSampledMemberCombined=endpoint.MemberCombined;
out.EndSampledReferenceCombinedDamage=endpoint.ReferenceCombinedDamage;
out.ConservativeSumRequiredFAT_MPa=s.ConservativeSumRequiredFAT_MPa;
out.ConservativeSumControlParent=s.ConservativeSumControlParent;
out.ReferenceCombinedDamage=s.ReferenceCombinedDamage;
out.MemberCombined=s.MemberCombined;
out.EnvelopeDefinition=s.EnvelopeDefinition;
out.FatigueProtocolVersion='strict-v2';
out.Scope='Whole physical member separate-channel spatial upper bound under the declared additive My/Mz scenario; no synchronous history or detail capacity qualification';
end
