function audit=analysis_validate_catalogue(C)
                                                                         
required={'ID','Family','Topology','ConnectionPackage','TopologyOrder','PackageOrder','Mass',...
 'FGeometry','FAugmented','Applicable','BaseRatio','ScreenStage','DiscoveryMask','TestMask',...
 'PilotStageCost','Preparation_s'};
assert(all(isfield(C,required)),'Analysis:Catalogue','Missing catalogue contract fields');
assert(~any(isfield(C,{'Truth','truth','FullTruth','allCosts','FullResponses','StoredStageCosts'})),...
 'Analysis:Leakage','Full response/cost vault cannot be supplied to a selector');
n=numel(C.ID);j=size(C.Applicable,2);assert(numel(unique(string(C.ID)))==n);
assert(iscolumn(C.ID)&&iscolumn(C.Family)&&iscolumn(C.Topology)&&iscolumn(C.ConnectionPackage));
assert(iscolumn(C.Mass)&&iscolumn(C.DiscoveryMask)&&iscolumn(C.TestMask)&&isrow(C.ScreenStage));
assert(numel(C.Family)==n&&numel(C.Topology)==n&&numel(C.ConnectionPackage)==n);
assert(all(isfinite(C.Mass)&C.Mass>0)&&numel(C.Mass)==n);
assert(size(C.FGeometry,1)==n&&size(C.FAugmented,1)==n);
assert(all(isfinite(C.FGeometry),'all')&&all(isfinite(C.FAugmented),'all'));
assert(size(C.FAugmented,2)>=size(C.FGeometry,2));
assert(isequal(size(C.BaseRatio),[n j])&&numel(C.ScreenStage)==j);
assert(all(ismember(C.ScreenStage,0:3))&&any(C.ScreenStage==0));
assert(numel(C.DiscoveryMask)==n&&numel(C.TestMask)==n);
assert(all(xor(logical(C.DiscoveryMask),logical(C.TestMask))));
assert(isempty(intersect(unique(string(C.Family(C.DiscoveryMask))),unique(string(C.Family(C.TestMask))))),...
 'Analysis:Leakage','A mother family crosses search/test partition');
known=isfinite(C.BaseRatio)&C.Applicable;
assert(~any(known&reshape(C.ScreenStage,1,[])>0,'all'),'Analysis:Leakage','Future FE label in input catalogue');
assert(all(C.BaseRatio(known)>=0));
assert(all(known(:,C.ScreenStage==0)|~C.Applicable(:,C.ScreenStage==0),'all'));
assert(isequal(size(C.PilotStageCost),[numel(C.TopologyOrder),3]));
assert(all(isfinite(C.PilotStageCost)&C.PilotStageCost>0,'all'));
assert(isscalar(C.Preparation_s)&&isfinite(C.Preparation_s)&&C.Preparation_s>=0);
assert(all(ismember(string(C.Topology),string(C.TopologyOrder))));
assert(all(ismember(string(C.ConnectionPackage),string(C.PackageOrder))));
audit=struct('Pass',true,'Candidates',n,'SearchCandidates',sum(C.DiscoveryMask),...
 'TestCandidates',sum(C.TestMask),'SearchFamilies',numel(unique(string(C.Family(C.DiscoveryMask)))),...
 'TestFamilies',numel(unique(string(C.Family(C.TestMask)))),'NoFutureLabels',true);
end
