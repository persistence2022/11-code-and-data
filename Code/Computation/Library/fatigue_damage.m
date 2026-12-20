function D=fatigue_damage(stressToFATPerNm,s)
                                                                      
                                                                    
                                                                            
assert(isreal(stressToFATPerNm)&&all(isfinite(stressToFATPerNm(:)))&&all(stressToFATPerNm(:)>=0));
shape=size(stressToFATPerNm);x=stressToFATPerNm(:);D=zeros(size(x));nz=x>0;
if any(nz)
    threshold=s.knee_ratio./x(nz);
    bins=discretize(threshold,[-Inf;s.ranges(:);Inf]);
                                                                      
    low=s.prefix_m2(bins);high=s.prefix_m1(end)-s.prefix_m1(bins);
    D(nz)=x(nz).^s.m1.*high/s.Nref + x(nz).^s.m2.*low/(s.Nk*s.knee_ratio^s.m2);
end
D=reshape(D,shape);
end
