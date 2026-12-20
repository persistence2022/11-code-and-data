function certified=analysis_mass_certificate(C,queried,knownFailure,incumbent,tolerance)
                                                                         
certified=false;if ~isfinite(incumbent),return;end
known=isfinite(C.BaseRatio)&C.Applicable;
rejected=any(known&C.BaseRatio>1+1e-10,2);
assert(numel(queried)==numel(knownFailure));rejected(queried(logical(knownFailure)))=true;
certified=~any(C.DiscoveryMask(:)&C.Mass(:)<incumbent-tolerance&~rejected);
end
