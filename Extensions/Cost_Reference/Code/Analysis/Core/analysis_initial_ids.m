function [ids,audit]=analysis_initial_ids(C,eligible,seed)
                                                                         
                                                                              
stream=RandStream('mt19937ar','Seed',seed);topos=string(C.TopologyOrder(:));packages=string(C.PackageOrder(:));
assert(numel(topos)==6&&numel(packages)==4);
topos=topos(randperm(stream,6));packages=packages(randperm(stream,4));
ids=zeros(12,1);used=strings(12,1);fallback=false(12,1);
for k=1:12
 topo=topos(ceil(k/2));package=packages(1+mod(k-1,4));
 pool=find(eligible(:)&string(C.Topology(:))==topo&string(C.ConnectionPackage(:))==package&~ismember(string(C.Family(:)),used));
 if isempty(pool)
  fallback(k)=true;
  pool=find(eligible(:)&string(C.Topology(:))==topo&~ismember(string(C.Family(:)),used));
 end
 assert(~isempty(pool),'Analysis:Initial','Insufficient input-eligible distinct families for all six forms');
 pool=pool(randperm(stream,numel(pool)));ids(k)=pool(1);used(k)=string(C.Family(ids(k)));
end
ids=ids(randperm(stream,12));
assert(numel(unique(string(C.Family(ids))))==12&&all(eligible(ids))&&~any(C.TestMask(ids)));
audit=struct('InputOnly',true,'Seed',seed,'IDs',string(C.ID(ids)),'BalancedPackageFallbackUsed',any(fallback),...
 'TopologyOrder',topos,'PackageOrder',packages,'DistinctFamilies',12);
end
