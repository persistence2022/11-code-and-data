function cache=prepare_elastic_stability(model,systemCache)
                                                                             
                                                                           
                                                                          
                                                                            
timer=tic;assert(nargin==2 && ~isempty(systemCache),'Computation:Cache','The exact current joint SystemCache is required.');
required={'k','p','free','cholK','kr','f','bags','roots','rootID'};
for k=1:numel(required),assert(isfield(systemCache,required{k}),'Computation:Cache','Missing %s',required{k});end
cache=systemCache;cache.model=model;cache.xyz=double(model.nodes);cache.nn=size(model.nodes,1);
cache.ne=numel(model.elements);cache.nd=size(cache.k,1);cache.free=cache.free(:);cache.T=cache.p(:,cache.free);
cache.EigenPermutation=1:size(cache.kr,1);cache.EigenChol=cache.cholK;
cache.FactorOrdering='Reuse exact symamd ordering of the explicit-joint solver';
cache.ElasticFactorNonzeros=nnz(cache.cholK);cache.EigenFactorNonzeros=nnz(cache.EigenChol);
assert(numel(cache.bags)==cache.ne&&size(cache.f,2)==numel(model.cases));
ii=cell(cache.ne,1);jj=ii;g0=ii;g1=ii;lengths=zeros(cache.ne,1);maxAsym=0;
for ie=1:cache.ne
 item=cache.bags{ie};b=item.B;
 assert(isfield(b,'BeamMap')&&size(b.BeamMap,1)==14,'Computation:JointMap','Physical beam map is required.');
 assert(size(b.BeamMap,2)==size(item.Map,1)&&size(item.Map,2)==numel(item.IDs));
 [u0,u1]=axial_geometric_matrix(b.L);C=b.BeamMap*item.Map;
 a0=C'*u0*C;a1=C'*u1*C;lengths(ie)=b.L;
 maxAsym=max([maxAsym,norm(a0-a0','fro'),norm(a1-a1','fro')]);
 [i,j]=ndgrid(item.IDs,item.IDs);ii{ie}=i(:);jj{ie}=j(:);g0{ie}=a0(:);g1{ie}=a1(:);
end
cache.GI=vertcat(ii{:});cache.GJ=vertcat(jj{:});cache.G0=vertcat(g0{:});cache.G1=vertcat(g1{:});
cache.GElement=repelem((1:cache.ne)',cellfun(@numel,g0));cache.Lengths=lengths;
cache.GeometricMapping='Map'' * BeamMap'' * G14 * BeamMap * Map, with exact physical-node rigid elimination';
cache.GeometricMaxAbsoluteAsymmetry=maxAsym;cache.PrepareSeconds=toc(timer);
cache.Scope='Axial initial-stress EB elastic bifurcation with explicit linear rotational springs and rigid-offset constraint curvature. No full 3D shear/moment initial-stress tangent, material failure, calibrated joint law or GMNIA claim.';
end
