function T=certificate_counts(root,output)
arguments
    root (1,1) string
    output (1,1) string
end
assert(~isfolder(output) && ~isfile(output))
P=jsondecode(fileread(fullfile(root,'Data','Analysis','configuration.json')));
A=fullfile(root,'Data','Analysis','Prepared');
B=fullfile(root,'Extensions','Independent_Families','Results');
pools=["Original","NewFamilies"];
bases=[A B];
searchDirs=[fullfile(root,'Results','Analysis','Search'),fullfile(B,'Benchmark')];
T=table(); Summary=table(); Candidates=table();
for t=1:2
    if t==1, ct="catalogue"; vt="vault"; else, ct="Catalogue"; vt="Vault"; end
    data=load(fullfile(bases(t),ct,'catalogue.mat'),'C'); C=data.C;
    v=load(fullfile(bases(t),vt,'sealed_vault.mat'),'truth');
    pool=C.DiscoveryMask(:);
    eligible=pool & ~any(C.Applicable & isfinite(C.BaseRatio) & C.BaseRatio>1+1e-10,2);
    feasible=pool & all(~C.Applicable | v.truth<=1+1e-10,2);
    assert(all(eligible(feasible)));
    mass=C.Mass(:); opt=min(mass(feasible)); best=find(feasible & mass<=opt+P.MassTolerance_kg);
    assert(isscalar(best));
    lower=eligible & mass<opt-P.MassTolerance_kg;
    required=lower; required(best)=true;
    assert(~any(feasible & lower) && ~any(eligible & ~required & mass<=opt+P.MassTolerance_kg));
    Candidates=[Candidates;table(repmat(pools(t),nnz(pool),1),string(C.ID(pool)),mass(pool),eligible(pool),feasible(pool),lower(pool),required(pool),'VariableNames',{'Pool','ID','Mass_kg','InputPass','Feasible','Lighter','Required'})];
    fs=dir(fullfile(searchDirs(t),'trajectories','*_830??.mat')); assert(numel(fs)==100);
    for j=1:numel(fs)
        v=load(fullfile(fs(j).folder,fs(j).name),'state'); s=v.state;
        ids=s.IDs(:); n=numel(ids); init=ids(1:s.InitialCount);
        assert(all(eligible(ids))&&numel(unique(ids))==n&&~any(s.NumericalFailure));
        assert(isequal(feasible(ids),s.Feasible(:)) && all(s.ExactInfeasible(:)==~feasible(ids)));
        b=nnz(required)+nnz(~required(init)); rem=nnz(required)-nnz(required(ids));
        assert(isequal(cumsum(required(ids))==nnz(required),s.MassOptimalityCertificate(:)));
        if s.Method=="Mass"
            assert(n==min(P.MaxQueries,b) && rem==max(b-n,0));
        end
        assert(n+rem>=b);
        T=[T;table(pools(t),string(s.Method),s.Seed,b,n,rem,n+rem-b,rem==0,'VariableNames',{'Pool','Policy','Seed','MinWithInitialization','Queries','Missing','ExtraQueries','Certified'})];
    end
    r=T(T.Pool==pools(t),:); q=r.MinWithInitialization;
    Summary=[Summary;table(pools(t),nnz(pool),nnz(eligible),nnz(feasible),opt,nnz(lower),nnz(required),min(q),max(q),mean(q),nnz(r.Certified),'VariableNames',{'Pool','PoolSize','InputPass','Feasible','Optimum_kg','Lighter','Minimum','MinWithInit','MaxWithInit','MeanWithInit','Certified'})];
end
mkdir(output);
writetable(Summary,fullfile(output,'certificate_summary.csv'));
writetable(Candidates,fullfile(output,'candidate_membership.csv'));
writetable(T,fullfile(output,'certificate_counts.csv'));
disp(Summary)
end

