function report=export_audit_draws(configurationPath,newOutputDirectory)
                                                                            
assert(~isfolder(newOutputDirectory));P=analysis_read_json(configurationPath);
assert(P.BootstrapSeed==2026101804&&P.BootstrapReplicates==2000);mkdir(newOutputDirectory);
a=RandStream('mt19937ar','Seed',P.BootstrapSeed);seedDraws=randi(a,20,20,2000);
b=RandStream('mt19937ar','Seed',P.BootstrapSeed);familyDraws=randi(b,16,16,2000);
seedFile=fullfile(newOutputDirectory,'seed_draws.csv');familyFile=fullfile(newOutputDirectory,'family_draws.csv');
writematrix(seedDraws,seedFile);writematrix(familyDraws,familyFile);
files=struct('Name',{'seed_draws.csv','family_draws.csv'},'SHA256',{analysis_hash_file(seedFile),analysis_hash_file(familyFile)});
report=struct('Pass',true,'ImplementationOnly',true,'Seed',P.BootstrapSeed,'Replicates',2000,...
 'ConfigurationSHA256',analysis_hash_file(configurationPath),'Files',files,'SourceSHA256',analysis_hash_file(mfilename('fullpath')+".m"),...
 'NewFESolves',0,'NewFits',0,'Scope','Exact prescribed resampling indices only; all interval arithmetic is recomputed independently in Python.');
analysis_write_json_new(fullfile(newOutputDirectory,'report.json'),report);
end
