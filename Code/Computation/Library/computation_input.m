function p=computation_input(name)
assert(isscalar(string(name))&&~contains(string(name),["/","\"]));
p=fullfile(computation_root(),'Data','Computational','Inputs',char(name));
assert(isfile(p),'Computation:MissingInput','Missing packaged input: %s',p);
end
