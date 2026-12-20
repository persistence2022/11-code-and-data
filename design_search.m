function q=design_search(C,eligible,oracle,start,policy,P)
reserve = endsWith(policy,"Prefix");
policy=erase(policy,"Prefix");
N=P.MaxQueries; n0=numel(start);
J=numel(C.ScreenStage); X=C.FAugmented; stage=reshape(C.ScreenStage,1,[]);
seen0=isfinite(C.BaseRatio)&C.Applicable;
selected=false(size(eligible)); ids=zeros(N,1); last=zeros(N,1); values=nan(N,J);
passed=false(N,1); failed=passed; certificate=passed;
cells=zeros(N,1); fitRows=zeros(N,1); fitCells=zeros(N,1);
incumbent=Inf; frozenM=[]; frozenS=[];
for k=1:N
    pool=find(eligible & ~selected);
    if k>n0 && isfinite(incumbent)
        pool=pool(C.Mass(pool)<incumbent-P.MassTolerance_kg);
    end
    assert(~isempty(pool));
    if reserve && k>n0 && numel(pool)>N-k+1
        [~,rank]=sortrows(table(C.Mass(pool),string(C.ID(pool))),[1 2]);
        pool=sort(pool(rank(1:N-k+1)));
    end
    if k<=n0
        i=start(k);
    elseif policy=="Mass"
        [~,idx]=sortrows(table(C.Mass(pool),string(C.ID(pool))),[1 2]);
        i=pool(idx(1));
    else
        [train,y]=information(ids(1:k-1),values(1:k-1,:),last(1:k-1),stage,policy,n0);
        fitRows(k)=numel(train); fitCells(k)=nnz(isfinite(y));
        if policy=="FrozenARD"
            if isempty(frozenM)
                ell=gp_tune_partial_ard(X(train,:),C.Topology(train),y,C.Family(train),P.GPOptions);
                design=find(C.DiscoveryMask);
                [mu,sig]=gp_partial_gp(X(train,:),C.Topology(train),y,X(design,:),C.Topology(design),ell,P.GPOptions);
                frozenM=nan(numel(C.ID),J); frozenS=frozenM;
                frozenM(design,:)=mu; frozenS(design,:)=sig;
            end
            mu=frozenM(pool,:); sig=frozenS(pool,:);
        else
            if mod(k-n0-1,P.GPOptions.RefreshEveryQueries)==0
                ell=gp_tune_partial_ard(X(train,:),C.Topology(train),y,C.Family(train),P.GPOptions);
            end
            [mu,sig]=gp_partial_gp(X(train,:),C.Topology(train),y,X(pool,:),C.Topology(pool),ell,P.GPOptions);
        end
        [ok,loc]=ismember(string(C.Topology(pool)),string(C.TopologyOrder)); assert(all(ok));
        cost=C.PilotStageCost(loc,:);
        if startsWith(policy,"DPOF")
            acquisition=@dpof_acquisition_scores; rule="dpof_every_query";
        else
            acquisition=@gp_acquisition_scores; rule="exploitation";
            if mod(k-n0,4)==0, rule="boundary_standard"; end
        end
        score=acquisition(mu,sig,C.Applicable(pool,:),seen0(pool,:),C.BaseRatio(pool,:), ...
            C.ScreenStage,C.Mass(pool),incumbent,cost,rule,true);
        assert(any(isfinite(score)));
        [~,idx]=sortrows(table(-score,string(C.ID(pool))),[1 2]);
        i=pool(idx(1));
    end
    assert(eligible(i) && ~selected(i) && ~C.TestMask(i));
    e=oracle(i); a=analysis_validate_observation(e,C,i); assert(~a.NumericalFailure);
    ids(k)=i; selected(i)=true; last(k)=e.CompletedStage;
    available=e.Observed & e.Applicable & stage>0;
    values(k,available)=e.Ratio(available);
    cells(k)=nnz(available);
    passed(k)=a.CertifiedFeasible; failed(k)=a.KnownInfeasible; assert(xor(passed(k),failed(k)));
    if passed(k),incumbent=min(incumbent,C.Mass(i));end
    certificate(k)=analysis_mass_certificate(C,ids(1:k),failed(1:k),incumbent,P.MassTolerance_kg);
    if k>=n0 && certificate(k),break;end
end
r=1:k;
q=table(r',ids(r),last(r),passed(r),certificate(r),cells(r),fitRows(r),fitCells(r), ...
    'VariableNames',{'Query','Index','LastStage','Feasible','Certified','LearnedAvailable','TrainingRows','TrainingCells'});
end

function [train,y]=information(ids,y,last,stage,policy,n0)
post=(1:numel(ids))'>n0;
partial=post & last<3;
switch policy
    case "FrozenARD"
        y(post,:)=NaN;
    case {"Complete","DPOFComplete"}
        y(partial,:)=NaN;
    case {"Earlier","DPOFEarlier"}
        y(partial & (stage>=last))=NaN;
end
use=any(isfinite(y),2);
assert(all(use(1:n0)) && all(isnan(y(:,stage==0)),'all'));
train=ids(use); y=y(use,:);
end
