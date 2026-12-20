function runs = rerun_selections(pools,methods,seeds)
arguments
    pools (1,:) string = ["Original","NewFamilies"]
    methods (1,:) string = ["Mass","Random","FrozenARD","UpdatedARD","UpdatedGeometry"]
    seeds (1,:) double = 83001:83020
end
assert(~isempty(pools) && all(ismember(pools,["Original","NewFamilies"])));
assert(~isempty(methods) && all(ismember(methods,["Mass","Random","FrozenARD","UpdatedARD","UpdatedGeometry"])));
assert(~isempty(seeds) && all(ismember(seeds,83001:83020)));
assert(numel(unique(seeds))==numel(seeds) && numel(unique(pools))==numel(pools) && numel(unique(methods))==numel(methods));
root=fileparts(mfilename('fullpath'));
oldPath=path; reset=onCleanup(@()path(oldPath));
addpath(fullfile(root,'Code','Analysis','Core'),fullfile(root,'Code','Analysis','GP'), ...
    fullfile(root,'Extensions','Independent_Families','Frozen_Source'));
runs=table();
for pool=pools
    L=load(fullfile(root,'Results','DecisionData',pool+".mat"));
    C=L.C; S=L.S; P=L.P;
    options=gp_options();
    f=fieldnames(options);
    for j=1:numel(f)
        a=options.(f{j}); b=P.GPOptions.(f{j});
        assert(isequal(a(:),b(:)),'Inconsistent model options');
    end
    P.GPOptions=options;
    P.CostCutoffs_s=Inf;
    oracle=analysis_make_replay_evaluator(C,S.truth,S.stageCosts);
    analysis_validate_catalogue(C);
    possible=C.DiscoveryMask(:) & ~any(C.Applicable & C.BaseRatio>1+1e-10,2);
    feasible=C.DiscoveryMask(:) & all(~C.Applicable | S.truth<=1+1e-10,2);
    mstar=min(C.Mass(feasible));
    needed=possible & (C.Mass<mstar-P.MassTolerance_kg | (feasible & C.Mass<=mstar+P.MassTolerance_kg));
    for seed=seeds
        for method=methods
            idx=cellfun(@(h) h.Method==method && h.Seed==seed,L.H);
            assert(nnz(idx)==1);
            h=L.H{idx};
            if pool=="Original"
                q=analysis_run_search(C,oracle,method,seed,P);
            else
                q=confirmation_run_search(C,oracle,method,seed,P);
            end
            ids=q.IDs(:); n=numel(ids);
            assert(n==numel(h.IDs) && isequal(ids,double(h.IDs(:))), ...
                'The candidate order differs for %s, %s, seed %d.',pool,method,seed);
            assert(all(possible(ids)) && ~any(C.TestMask(ids)) && ~any(q.NumericalFailure));
            assert(numel(unique(ids))==n && numel(unique(C.Family(ids(1:12))))==12);
            if method==methods(1), initial=ids(1:12); end
            assert(isequal(initial,ids(1:12)));
            failed=C.Applicable(ids,:) & S.truth(ids,:)>1+1e-10;
            stage=repmat(reshape(C.ScreenStage,1,[]),n,1);
            last=min([3*ones(n,1) stage+4*(~failed)],[],2);
            observed=(stage<=last);
            ratios=S.truth(ids,:); ratios(~observed | ~C.Applicable(ids,:))=NaN;
            assert(isequal(q.Observed,observed) && isequaln(ratios,q.Y));
            assert(isequal(q.StageCosts_s,S.stageCosts(ids,:).*((0:3)<=last)));
            assert(isequal(feasible(ids),q.Feasible(:)) && all(q.ExactInfeasible(:)==~feasible(ids)));
            certified=cumsum(needed(ids))==nnz(needed);
            assert(isequal(certified,q.MassOptimalityCertificate(:)));
            assert(n==P.MaxQueries || certified(end));
            nr=nnz(observed & C.Applicable(ids,:));
            row=table(pool,method,seed,n,nr,certified(end), ...
                'VariableNames',{'Task','Method','Seed','Queries','AvailableRatios','Certified'});
            runs=[runs;row];
        end
        fprintf('%s  %d  %d sequences complete\n',pool,seed,height(runs));
    end
end
end
