function write_orders(steps,filename)
hasTimes=ismember("Cumulative_s",string(steps.Properties.VariableNames));
assert(steps.Query(1)==1);
first=find(steps.Query==1); stop=[first(2:end)-1;height(steps)];
orders=steps(first,{'Task','Method','Seed'});
if ismember("Cap",string(steps.Properties.VariableNames)), orders.Cap=steps.Cap(first); end
orders.Indices=strings(height(orders),1);
if hasTimes, orders.Cumulative_s=strings(height(orders),1); end
for k=1:numel(first)
    v=steps(first(k):stop(k),:);
    assert(isequal(v.Query,(1:height(v))') && all(v.Task==v.Task(1)) && ...
        all(v.Method==v.Method(1)) && all(v.Seed==v.Seed(1)));
    orders.Indices(k)=strjoin(string(v.Index),' ');
    if hasTimes
        orders.Cumulative_s(k)=strjoin(compose('%.15g',v.Cumulative_s),' ');
    end
end
writetable(orders,filename);
end

