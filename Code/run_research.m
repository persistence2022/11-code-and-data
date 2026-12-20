function result=run_research(domain,action,varargin)
                                                                           
           
                                        
                                                                             
                                                                              
                                                                     
here=fileparts(mfilename('fullpath'));maxNumCompThreads(2);
switch string(domain)
 case "computation"
  addpath(fullfile(here,'Computation'),'-begin');result=run_computation(action,varargin{:});
 case "analysis"
  addpath(fullfile(here,'Analysis'),'-begin');result=run_analysis(action,varargin{:});
 otherwise
  error('Research:Domain','Choose computation or analysis.');
end
end
