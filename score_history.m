function row=score_history(C,truth,eligible,P,q)
ok=C.DiscoveryMask(:) & all(~C.Applicable | truth<=1+1e-10,2);
opt=min(C.Mass(ok)); hit=ok & C.Mass<=opt+P.MassTolerance_kg; assert(nnz(hit)==1);
necessary=(eligible & C.Mass<opt-P.MassTolerance_kg) | hit;
ids=q.Index; n=height(q); cap=P.MaxQueries;
assert(isequal(q.Feasible,ok(ids)) && numel(unique(ids))==n && all(eligible(ids)));
assert(isequal(cumsum(necessary(ids))==nnz(necessary),q.Certified));
assert(q.Certified(end) || n==cap);
lo=nnz(necessary)+nnz(~necessary(ids(1:12)));
if q.Certified(end),assert(n>=lo);end
f=find(q.Feasible,1); h=find(hit(ids),1);
found=~isempty(f); returned=~isempty(h);
if ~found,f=cap;end
if ~returned,h=cap;end
mass=C.Mass(ids); mass(~q.Feasible)=Inf;
loss=[1;max(0,1-opt./cummin(mass))];
area=(sum(loss(1:n))+(cap-n)*loss(end))/cap;
row=table(n,found,returned,q.Certified(end),f,h,h-f,area,lo, ...
    'VariableNames',{'Queries','FeasibleReturned','OptimumReturned','Certified','FirstFeasible','FirstOptimum','AfterFeasibility','QueryArea','CertificateBound'});
end
