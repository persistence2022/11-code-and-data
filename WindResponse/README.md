# Wind projection and design selection

## Scope

The comparison varies the area used to calculate solidity and wind pressure. For the assigned-panel calculation, the solver selects members by panel and clips their projected rectangles to that panel. For the complete union, each elevation strip includes every projected member rectangle intersecting the strip. Both calculations use the same exterior boundaries at 0 and 81.9 m. Overlaps within each strip contribute once. The alternative changes the area and its associated coefficient in each strip. Allocation of that strip's resultant to the original panel elements still uses diameter times projected length. Both the interface and hub ultimate cases include this wind. The fixed transition, load combinations, section schedule, joint law, fatigue spectra and reference strengths remain the same within a comparison.

## Public calculation

Run from the parent folder containing the main study data. Use Python 3.10 or later with assertions enabled. The calculation uses the standard library and requires an unused output path.

    python -B WindResponse/select_wind.py wind_tables

The input records in this folder are finite-element response ratios and quantities derived from the two wind projections. The independent integration of projected areas uses ProjectionGeometry/Results/panels.csv. The assigned-panel reference records for design selection also come from Records/ScreenRatios.csv, Results/MatchedDesign/candidates.csv and ConnectionStudy/Results/walls.csv in the parent folder.

* selection.csv lists the 143 catalogue designs and three modified schedules evaluated under the complete union. The first 18 rows also have paired calculations of area, force, moment and all checks with the assigned-panel projection. Offset_mm changes all three leg thickness zones by the stated amount. Thin4, TestThin2 and NewThin2 denote the three modified schedules. These cases are outside their respective catalogues.
* Records/complete_ratios.csv and Records/assigned_ratios.csv contain the dimensionless ratios. An empty crossbar field means that the design has no crossbars. Mass is the sum for lattice members and modeled plates in kilograms.
* Records/panels.csv contains the geometry, coefficients and characteristic force for each elevation band in the paired cases. MuS denotes the final shape coefficient and BetaUsed the dynamic amplification. Records/wind.csv gives grouped quantities for both azimuths. AddedWindForce_N and AddedWindMoment_Nm refer only to the added lattice and transition wind. The latter is the magnitude of its horizontal overturning moment about the base. LatticeForce_N excludes the transition.
* retained_cases.csv specifies one connection check and one governing interface load case for each of 370 further designs. The chosen check had the largest original connection ratio. Records/retained_ratios.csv gives the updated ratio for that check in that load case, maximized over the relevant connection locations. A single ratio above the limit suffices for rejection. It need not remain the maximum over the complete set of load cases.

## Reading the results

The following tables are produced in the output folder. The corresponding results for the study are in Results here. The numerical acceptance limit for an applicable ratio is 1 + 10⁻¹⁰.

* population.csv summarizes membership in the feasible set. admission.csv shows the basis for each of the 1,236 input-admissible designs. Complete uses every applicable ratio, Fatigue uses the largest of the fatigue ratios, and RetainedCase uses the single recomputed connection check. Fatigue demands follow from independent unit-load responses and the prescribed spectra, so changing the projection leaves them unchanged. Fatigue and RetainedCase report sufficient evidence of rejection. Only Complete supplies an overall maximum.
* prefix.csv identifies all admissible designs through the original minimum in each scenario. A fatigue ratio above the limit excludes a design. Every other design in that prefix has all checks recomputed. The incumbent must pass the complete-union calculation to bound the prefix. minima.csv takes the first passing design in mass order. Its rejection statistic is the smallest reported value among the rejected lighter designs. A fatigue-only value can be lower than the maximum of all ratios. Bolt105 multiplies the flange-bolt ratio by 1.05 and Leg1015 divides the leg fatigue ratio by 1.015. These two perturbations use the structural responses associated with the respective projection rule.
* governing.csv compares all applicable checks for the 146 schedules in selection.csv. CheckChanges counts threshold crossings in either direction for individual checks. Feasibility concerns the entire schedule.
* area_comparison.csv pairs polygon clipping in the structural calculation with integration of horizontal section widths. Difference_m2 is polygon minus section integral. All four plate packages of a family and topology have identical external member diameters. The three modified schedules also retain these diameters, allowing comparisons with the same geometric representative.
* wind_change.csv reports 100 times the complete-to-assigned ratio minus 100 for the four wind quantities at each azimuth. Inference on candidate order here concerns the minimum in the fixed mass list. The published learning trajectories use the assigned-panel responses.

## Structural calculation with the original industrial inputs

The structural runs used MATLAB R2024b. The archived computational environment contains Code/Computation with its input manifest and Data/Computational/Inputs. The model archive also supplies a trace.mat for each design under Data/Computational/Records or Extensions/Independent_Families/Data/Records. Use absolute paths for the two archive roots and a new working directory for the outputs. Set archive, models and destination in MATLAB to those paths. Start MATLAB in the parent folder containing WindResponse.

    root = pwd;
    addpath(fullfile(root,'WindResponse'));
    wind_response(archive,root,fullfile(destination,'assigned'),1:18,false);
    wind_response(archive,root,fullfile(destination,'complete'),1:146,true);
    retained_case(archive,models,fullfile(destination,'retained'),1:370);

wind_response runs the full solver, including six vibration modes and 88 distinct ultimate cases for the elastic instability calculation. The complete-union calculation places CompleteUnion/candidate_wind.m first on the function path for the duration of the call. retained_case rebuilds the stiffness and mode solution, updates the distributed wind in the selected case and solves both static load vectors. The assigned-panel check is compared with the archived ratio before the alternative value is retained.

The following Python commands take the three MATLAB output folders as inputs and construct new numerical tables. Substitute the actual paths. The last two output folders must be new.

    python -B WindResponse/reduce_response.py assigned complete retained reduced_records
    python -B WindResponse/select_wind.py reduced_tables . reduced_records
