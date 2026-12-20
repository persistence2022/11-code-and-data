function ctx=fatigue_context(varargin)
                                                                               
c=jsondecode(fileread(computation_input('configuration.json')));ctx=c.fatigue;
ctx.source_path=computation_input('markov_normalized_long.csv');
ctx.r3root=fileparts(ctx.source_path);
assert(strcmp(file_sha256(ctx.source_path),ctx.source_sha256));
end
