function cache=full_stability_prepare(model,systemCache)
                                                                                  
cache=prepare_elastic_stability(model,systemCache);timer=tic;
cache.FullGeometricCoefficients=zeros(numel(cache.GI),9);geometryCache=containers.Map('KeyType','char','ValueType','any');offset=0;
for e=1:cache.ne
 item=cache.bags{e};b=item.B;key=sprintf('%.17g',b.L);
 if isKey(geometryCache,key),basis=geometryCache(key);
 else
  basis=zeros(14,14,9);
  for j=1:9
   a=zeros(1,9);a(j)=1;basis(:,:,j)=beam_full_geometric(b.L,a(1:2),a(3:5),a(6:8),a(9));
  end
  geometryCache(key)=basis;
 end
 C=b.BeamMap*item.Map;count=numel(item.IDs)^2;
 for j=1:9,g=C'*basis(:,:,j)*C;cache.FullGeometricCoefficients(offset+(1:count),j)=g(:);end
 offset=offset+count;
end
assert(offset==numel(cache.GI));cache.FullHessianPrepare_s=toc(timer);cache.UniquePhysicalLengths=geometryCache.Count;
cache.Scope='Complete declared Green/director beam strain Hessian, nonlinear Hermite endpoint tangent, fixed-global distributed dead-load external Hessian and rigid-offset curvature. Linear springs; elastic conditional multiplier, not material/joint nonlinear collapse.';
end
