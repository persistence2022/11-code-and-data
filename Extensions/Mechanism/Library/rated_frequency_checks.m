function [checks,summary]=rated_frequency_checks(frequency_hz,rpm,uncertainty,gap)
                                                        
                                                                        
                                                                                     
                                                                                
arguments
    frequency_hz (:,1) double {mustBePositive,mustBeFinite}
    rpm (1,1) double {mustBePositive,mustBeFinite}
    uncertainty (1,1) double {mustBeNonnegative,mustBeFinite}
    gap (1,1) double {mustBePositive,mustBeFinite}
end
assert(uncertainty<1&&gap<1,'Computation:Frequency','Invalid uncertainty or margin.');
assert(issorted(frequency_hz),'Computation:Frequency','Modes must be ordered by increasing frequency.');
lo=frequency_hz*(1-uncertainty);hi=frequency_hz*(1+uncertainty);
rows=cell(2*numel(frequency_hz),1);k=0;
for mode=1:numel(frequency_hz)
    for harmonic=[1,3]
        k=k+1;excitation=harmonic*rpm/60;
        ratios=[excitation/hi(mode),excitation/lo(mode)];
        worstGap=max([ratios(1)-1,1-ratios(2),0]);
        rows{k}=table(mode,harmonic,frequency_hz(mode),lo(mode),hi(mode),excitation,ratios(1),ratios(2),worstGap,gap,worstGap+1e-14>=gap,...
            'VariableNames',{'Mode','Harmonic','Frequency_Hz','FrequencyLower_Hz','FrequencyUpper_Hz','Excitation_Hz','RatioLower','RatioUpper','WorstRelativeGap','MinimumRequiredGap','Passed'});
    end
end
checks=vertcat(rows{:});ratedRatio=rpm/60/lo(1);ratioPass=ratedRatio<=.95+1e-14;
summary=struct('AllRatedHarmonicsClear',all(checks.Passed),'MinimumWorstRelativeGap',min(checks.WorstRelativeGap),...
    'RatedSpeed_rpm',rpm,'Uncertainty',uncertainty,'Gap',gap,...
    'RatedToFirstModeWorstRatio',ratedRatio,'RatedProxyFirstModeRatioPass',ratioPass,...
    'AllRatedCriteriaPass',all(checks.Passed)&&ratioPass,...
    'FloatingComparisonTolerance',1e-14,...
    'MaximumOperatingSpeedCriterionStatus','NOT_EVALUATED_NOT_WITHIN_RATED_ONLY_SCOPE',...
    'Scope','Complete-tower modes against rated 1P/3P including the supplied modal-frequency uncertainty; no whole-speed-range claim.');
end
