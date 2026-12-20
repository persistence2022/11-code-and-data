function Summary = paired_discovery(root, destination)
arguments
    root (1,1) string
    destination (1,1) string
end
assert(~isfolder(destination) && ~isfile(destination),'Use a new output directory.');
P = jsondecode(fileread(fullfile(root,'Data','Analysis','configuration.json')));
cap = P.MaxQueries;
tol = P.MassTolerance_kg;
assert(cap==120 && tol==1e-7 && P.AUCBudget_s==2700 && P.PrimaryBudget_s==1800);
draw = readmatrix(fullfile(root,'Data','Analysis','Bootstrap','seed_draws.csv'));
rs = RandStream('mt19937ar','Seed',P.BootstrapSeed);
assert(isequal(draw,randi(rs,20,20,2000)));
seeds = (83001:83020)';
methods = ["UpdatedARD","FrozenARD","UpdatedGeometry","Mass","Random"];
pools = ["Original","NewFamilies"];
A = fullfile(root,'Data','Analysis','Prepared');
B = fullfile(root,'Extensions','Independent_Families','Results');
catalogues = [fullfile(A,'catalogue'),fullfile(B,'Catalogue')];
vaults = [fullfile(A,'vault'),fullfile(B,'Vault')];
search = [fullfile(root,'Results','Analysis','Search'),fullfile(B,'Benchmark')];
metrics = ["FirstFeasible","FirstOptimum","AfterFeasibility", ...
           "Loss1800","LossArea2700","LossArea120Queries"];
Rows = table();
Summary = table();
for t = 1:2
    data = load(fullfile(catalogues(t),'catalogue.mat'),'C');
    C = data.C;
    V = load(fullfile(vaults(t),'sealed_vault.mat'),'truth','stageCosts');
    assert(isequal(size(V.truth),size(C.Applicable)));
    assert(all(isfinite(V.truth(C.Applicable))));
    use = C.DiscoveryMask(:);
    feasible = use & all(~C.Applicable | V.truth<=1+1e-10,2);
    mstar = min(C.Mass(feasible));
    assert(isfinite(mstar) && mstar>0);
    costs = readtable(fullfile(search(t),'cost_endpoints.csv'),'TextType','string');
    events = readtable(fullfile(search(t),'first_events.csv'),'TextType','string');
    sample = zeros(numel(seeds),numel(methods),numel(metrics));
    for i=1:numel(seeds)
        seed = seeds(i);
        for k=1:numel(methods)
            method = methods(k);
            name = method+"_"+string(seed)+".mat";
            data = load(fullfile(search(t),'trajectories',name),'state');
            S = data.state;
            ids = S.IDs(:);
            n = numel(ids);
            assert(S.Method==method && S.Seed==seed && ~any(S.NumericalFailure));
            assert(n<=cap && n==numel(unique(ids)) && all(use(ids)));
            assert(S.InitialCount==12 && numel(unique(C.Family(ids(1:12))))==12);
            if k==1, initial=ids(1:12); end
            assert(isequal(ids(1:12),initial));
            assert(isequal(feasible(ids),S.Feasible(:)));
            last = 3*ones(n,1);
            for stage = 3:-1:0
                exceeded = any(V.truth(ids,C.ScreenStage==stage)>1+1e-10,2);
                last(exceeded) = stage;
            end
            prefix = reshape(C.ScreenStage,1,[])<=last;
            assert(isequal(prefix,logical(S.Observed)));
            labels = V.truth(ids,:);
            labels(~prefix) = NaN;
            assert(isequaln(labels,S.Y));
            stageCost = V.stageCosts(ids,:).*((0:3)<=last);
            assert(isequal(stageCost,S.StageCosts_s));
            time = S.CommonPreparation_s+cumsum(sum(stageCost(:,2:4),2)+S.SelectorElapsed_s(:));
            assert(max(abs(time-S.CumulativeQueryEquivalent_s(:)))<1e-8);
            assert(time(end)<=P.AUCBudget_s && all(diff(time)>0));
            mass = reshape(C.Mass(ids),[],1);
            mass(~feasible(ids)) = Inf;
            mass = cummin(mass);
            assert(isequal(isfinite(mass),isfinite(S.BestMass_kg(:))));
            assert(all(mass(isfinite(mass))==S.BestMass_kg(isfinite(mass))));
            qf = find(isfinite(mass),1);
            qo = find(mass<=mstar+tol,1);
            ff = ~isempty(qf);
            fo = ~isempty(qo);
            assert(n==cap || (fo && S.MassOptimalityCertificate(end)));
            if ~ff, qf=cap; end
            if ~fo, qo=cap; end
            assert(qf<=qo);
            L = [1;max(0,1-mstar./mass)];
            loss = L(1+nnz(time<=P.PrimaryBudget_s));
            area = dot(L,diff([0;time;P.AUCBudget_s]))/P.AUCBudget_s;
            queryArea = (sum(L(1:n))+(cap-n)*L(end))/cap;
            idx = costs.Method==method & costs.Seed==seed;
            assert(abs(loss-costs.NormalizedLoss(idx & costs.Budget_s==P.PrimaryBudget_s))<1e-12);
            assert(abs(area-costs.NormalizedLossAUC(idx & costs.Budget_s==P.AUCBudget_s))<1e-12);
            ev = events(events.Method==method & events.Seed==seed,:);
            ii = ev.Event=="first_feasible";
            jj = ev.Event=="first_optimum";
            assert(ff==ev.Found(ii) && (~ff || qf==ev.QueryIndex(ii)));
            assert(fo==ev.Found(jj) && (~fo || qo==ev.QueryIndex(jj)));
            x = [qf qo qo-qf loss area queryArea];
            sample(i,k,:) = x;
            row = table(pools(t),method,seed,n,ff,fo,S.MassOptimalityCertificate(end), ...
                'VariableNames',{'Task','Method','Seed','Queries','FeasibleReturned','OptimumReturned','Certified'});
            Rows = [Rows;[row,array2table(x,'VariableNames',metrics)]]; 
        end
    end
    for k=2:numel(methods)
        for j=1:numel(metrics)
            a = sample(:,1,j);
            b = sample(:,k,j);
            d = a-b;
            reps = sort(mean(d(draw),1));
            ci = interp1(1:numel(reps),reps,1+[.025 .975]*(numel(reps)-1));
            row = table(pools(t),methods(1),methods(k),metrics(j),mean(a),mean(b), ...
                mean(d),ci(1),ci(2),nnz(d<0),nnz(d==0),nnz(d>0), ...
                'VariableNames',{'Task','Method','Comparator','Metric','MethodMean','ComparatorMean', ...
                'Difference','Lower95','Upper95','Lower','Tied','Higher'});
            Summary = [Summary;row]; 
        end
    end
end
mkdir(destination);
writetable(Rows,fullfile(destination,'discovery_by_seed.csv'));
writetable(Summary,fullfile(destination,'paired_discovery.csv'));
end

