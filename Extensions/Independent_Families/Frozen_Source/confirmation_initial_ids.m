function [ids,audit]=confirmation_initial_ids(C,eligible,seed)
                                                                            
stream=RandStream('mt19937ar','Seed',seed);
topos=["X1";"X2"];packages=string(C.PackageOrder(:));
topos=topos(randperm(stream,2));packages=packages(randperm(stream,4));
ids=zeros(12,1);used=strings(12,1);fallback=false(12,1);
for k=1:12
 topo=topos(ceil(k/6));package=packages(1+mod(k-1,4));
 pool=find(eligible(:)&C.Topology==topo&C.ConnectionPackage==package&~ismember(C.Family,used));
 if isempty(pool)
  fallback(k)=true;
  pool=find(eligible(:)&C.Topology==topo&~ismember(C.Family,used));
 end
 assert(~isempty(pool),'Confirmation:Initial','Fewer than twelve eligible distinct families');
 pool=pool(randperm(stream,numel(pool)));ids(k)=pool(1);used(k)=C.Family(ids(k));
end
ids=ids(randperm(stream,12));
assert(numel(unique(C.Family(ids)))==12&&all(eligible(ids))&&~any(C.TestMask(ids)));
audit=struct('InputOnly',true,'Seed',seed,'IDs',C.ID(ids),'BalancedPackageFallbackUsed',any(fallback),...
 'TopologyOrder',topos,'PackageOrder',packages,'DistinctFamilies',12,'Task','Independent X1 and X2 geometry-family confirmation');
end
