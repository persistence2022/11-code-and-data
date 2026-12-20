function root=computation_root()
                                                                       
root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
assert(isfolder(fullfile(root,'Data','Computational','Inputs')));
end
