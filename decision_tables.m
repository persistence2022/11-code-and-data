function [candidates,groups,orders]=decision_tables(destination)
arguments
    destination (1,1) string = ""
end
if destination~=""
    assert(~isfolder(destination) && ~isfile(destination),'Choose a new output directory.');
end
root=fileparts(mfilename('fullpath'));
candidates=table(); groups=table(); orders=table();
packages=["B00","B10","B01","B11"];
limit=1+1e-10;
for pool=["Original","NewFamilies"]
    data=load(fullfile(root,'Results','DecisionData',pool+".mat"));
    C=data.C; ratios=data.S.truth; n=numel(C.ID);
    assert(isequal(string(C.ScreenNames(15:16))',["GussetCentralPlate","GussetCoverPlates"]) || ...
           isequal(string(C.ScreenNames(15:16)),["GussetCentralPlate","GussetCoverPlates"]));
    assert(all(C.Applicable(:,15:16),'all') && all(isfinite(ratios(C.Applicable))));
    ratios(~C.Applicable)=NaN;
    stage=repmat(reshape(C.ScreenStage,1,[]),n,1);
    last=min([3*ones(n,1),stage+4*(~(ratios>limit))],[],2);
    eligible=~any(C.Applicable & C.BaseRatio>limit,2);
    assert(isequal(eligible,last>0));
    known=nnz(C.ScreenStage==0); assert(known==1);
    labels=sum(C.Applicable & stage<=last & stage>0,2);
    ok=all(~C.Applicable | ratios<=limit,2);
    other=max(ratios(:,1:14),[],2,'omitnan');
    part=repmat(pool,n,1); part(C.TestMask)="FixedTest";
    T=table(part,(1:n)',string(C.ID),string(C.Family),string(C.Topology),string(C.ConnectionPackage), ...
        C.Mass,eligible,last,labels,ratios(:,15),ratios(:,16),other,ok, ...
        'VariableNames',{'Set','Index','Design','Family','Form','Package','Mass_kg','Eligible','LastStage', ...
        'LearnedAvailable','Central','Covers','OtherMaximum','Feasible'});
    candidates=[candidates;T];
    key=string(C.Family)+"_"+string(C.Topology); keys=unique(key);
    assert(numel(keys)*4==n);
    for j=1:numel(keys)
        rows=find(key==keys(j)); assert(numel(rows)==4);
        [found,idx]=ismember(packages,T.Package(rows)); assert(all(found));
        p=rows(idx); r=T(p,:); assert(numel(unique(r.Set))==1);
        y=r.Feasible;
        z=max([r.Central(2),r.Covers(3),r.OtherMaximum(1)]);
        actual=max([r.Central(4),r.Covers(4),r.OtherMaximum(4)]);
        assert((actual<=limit)==y(4));
        residual=max(abs([r.Central(2)-r.Central(4),r.Covers(3)-r.Covers(4),r.OtherMaximum(1)-r.OtherMaximum(4)]));
        assert(abs(actual-z)<=residual+1e-12);
        effect=double(y(4))-double(y(2))-double(y(3))+double(y(1));
        missed=y(4) && ~any(y(1:3));
        stable=abs(z-limit)>residual;
        if stable,assert((z<=limit)==y(4));end
        row=table(r.Set(1),r.Family(1),r.Form(1),y(1),y(2),y(3),y(4),effect,missed, ...
            r.Central(1)>limit,r.Covers(1)>limit,r.Covers(2)>limit,r.Central(3)>limit, ...
            z,actual,residual,stable,(z<=limit), ...
            'VariableNames',{'Set','Family','Form','B00','B10','B01','B11','Interaction','JointOnly', ...
            'BaselineCentralFail','BaselineCoverFail','CentralUpgradeCoverFail','CoverUpgradeCentralFail', ...
            'RecombinedMaximum','JointMaximum','ResidualBound','MarginExceedsBound','RecombinedPass'});
        screens=reshape(string(C.ScreenNames),1,[]);
        names=screens(1:14);
        row.OtherController=strjoin(names(abs(ratios(p(4),1:14)-r.OtherMaximum(4))<=1e-10),' ');
        row.OtherFailed=strjoin(names(ratios(p(4),1:14)>limit),' ');
        row.JointController=strjoin(screens(abs(ratios(p(4),:)-actual)<=1e-10),' ');
        row.FailAfterCentral=strjoin(screens(ratios(p(2),:)>limit),' ');
        row.FailAfterCover=strjoin(screens(ratios(p(3),:)>limit),' ');
        row.PlateOnlyFalsePass=max(r.Central(4),r.Covers(4))<=limit && ~y(4);
        assert(~row.PlateOnlyFalsePass || (r.OtherMaximum(4)>limit && max(r.Central(4),r.Covers(4))<=limit));
        if missed
            assert(row.FailAfterCentral=="GussetCoverPlates" && row.FailAfterCover=="GussetCentralPlate");
        end
        groups=[groups;row];
    end
    for j=1:numel(data.H)
        h=data.H{j}; ids=double(h.IDs(:)); k=numel(ids);
        assert(all(C.DiscoveryMask(ids)) && all(eligible(ids)));
        t=table(repmat(pool,k,1),repmat(h.Method,k,1),repmat(h.Seed,k,1),(1:k)',ids,h.Time(:), ...
            'VariableNames',{'Task','Method','Seed','Query','Index','Cumulative_s'});
        orders=[orders;t];
    end
end
if destination~=""
    mkdir(destination);
    exact=candidates;
    for field=["Mass_kg","Central","Covers","OtherMaximum"]
        exact.(field)=compose('%.17g',candidates.(field));
        assert(isequal(str2double(exact.(field)),candidates.(field)));
    end
    writetable(exact,fullfile(destination,'candidates.csv'));
    writetable(groups,fullfile(destination,'plate_pairs.csv'));
    write_orders(orders,fullfile(destination,'order.csv'));
end
end
