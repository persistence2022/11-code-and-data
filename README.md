# Learning from rejected designs in staged structural checks for lattice–tubular wind turbine towers

## Design selection from derived responses

Open MATLAB R2024b in the directory containing replay_decisions.m. These analyses require no original load data. Each entry point locates the supporting code relative to its own file.

    estimates = replay_decisions();
    updated = replay_decisions("UpdatedARD",83001);
    frozen = replay_decisions("FrozenARD",83001);

The first call gives the paired loss at 1,800 query-equivalent seconds, mean loss area through 2,700 seconds, query indices of the first feasible and optimal designs and the minimum query count for certification. The two pools contain 768 and 192 designs. Five policies share the same twelve initial designs within each of twenty seeds per pool. Each pointwise interval uses 2,000 paired bootstrap samples. A missed event is assigned the cap and has a separate return indicator.

Optional arguments also repeat selection for a policy and seed in both pools. Valid names are Mass, Random, FrozenARD, UpdatedARD and UpdatedGeometry. The following command refits and reselects all 200 trajectories for seeds 83001 through 83020. The reference costs are the measured cumulative times associated with each published trajectory. New fitting times depend on the computer.

    runs = rerun_selections();

## Plate comparisons and paired experiments

Run the following commands from the same directory. The destination for each call must be new. Retain the supplied results for comparison. One seed can be passed in place of a range to inspect individual trajectories.

    out = tempname;
    mkdir(out);
    [candidates,groups,orders] = decision_tables(fullfile(out,'MatchedDesign'));
    [info,infoEffects,infoSteps] = study_information(fullfile(out,'Information'),84001:84064,"information");
    [rank,rankEffects,rankSteps] = study_information(fullfile(out,'Ranking'),85001:85064,"crossed");
    [caps,capEffects,capSteps] = study_certificates(fullfile(out,'CertificatePolicy'),86001:86064);

MatchedDesign contains the central and cover ratios, maximum of other applicable checks, mass in kilograms and outcomes for 1,344 designs. The 336 paired groups use the unit rotational multiplier. B10 strengthens the central plate, B01 the covers and B11 both. The perturbation comparison uses the actual B11 ratios. The fixed test families enter these structural comparisons but supply no training data to either main search. A retrospective replay confined to the fixed test set is described below.

Information varies the responses used for model fitting after initialization. Complete retains only designs that reached the last stage. Earlier additionally retains stages strictly preceding early rejection. UpdatedARD learns from all observed applicable responses. Ranking crosses the three choices with two rankings. CertificatePolicy compares mass order and the same two rankings with and without a restriction to the lightest active designs that fit the remaining query budget. Caps of 214 and 65 equal the required counts for the known optima plus twelve initial slots. All three experiments use separate sets of 64 paired starts per pool and 10,000 paired resamples per contrast. The intervals describe variability over starts on the fixed catalogues.

## Data and units

Results/DecisionData contains the numerical inputs. C describes designs, membership, mass, eligibility and stage cost estimates. S holds the computed check ratios and stage costs. P contains search parameters. H contains the candidate indices and cumulative costs of the twenty-start comparisons. Evaluation reveals only the requested candidate and the responses through its stopping stage. The complete response table supplies reference outcomes to the scoring functions.

Results/Discovery and Results/Certification summarize first events and mandatory candidates for the twenty-start comparisons. Each order.csv lists one trajectory per row. Indices are one-based and refer to the Index column within the appropriate candidate set. The original pool preserves its indices in the combined original catalogue. Cumulative_s is in seconds. FirstFeasible and FirstOptimum are capped query indices. Queries counts the completed evaluations. Certified is one when the incumbent and every required rejection have been verified. QueryArea is mean loss before each query with terminal loss carried forward to the cap. It is dimensionless. The contrasts are differences in the original metric units. Table S69 multiplies area differences by 100 to express percentage points.

## Independent arithmetic

From the same directory, use a standard Python interpreter with assertions enabled. Both scripts use the standard library. The first evaluates the contrasts from candidate tables and query orders. The second enumerates lists with one to eight distinct mass ranks, all nonempty feasible subsets and the choices allowed by the mass prefix.

    python -B recalculate_outcomes.py
    python -B check_prefix.py

Table 5 uses Ranking. Table 7 reports the new catalogue timing experiment. Table 8 uses CertificatePolicy. Table S62 and Figure S10 use MatchedDesign. Tables S63 to S66 and Figure S11 use Information and Ranking. Tables S67 to S69 and Figure S12 use CertificatePolicy.

## Inputs for structural recalculation

The original finite-element calculation in run_study.m requires the industrial load workbook, native model inputs, supporting records and configuration. The decision and feedback calculations use the supplied numerical responses. See Dependencies_and_Third_Party_Notices.txt for the software environment.

## Additional comparisons and proofs

The following commands use the same derived data. The two new output
directories must not exist before running. Keep the extracted directory
structure intact. Use Python 3.10 or newer with NumPy 2.x and assertions
enabled. The files under Results in each analysis folder are reference
outputs. The two analyses remain separate from the MATLAB search above.

    python -B prefix_identity.py
    python -B StructuralDiagnostics/structural_diagnostics.py
    python -B BudgetBenchmarks/benchmark.py budget_replication
    python -B BudgetBenchmarks/holdout.py fixed_replication

Section S19 gives the mass ordering result tested by prefix_identity.py.
Tables 6 (fixed scores), 9, S70 and S71 use BudgetBenchmarks/Results. Compare these files
with budget_replication. Saved multivariate orders are scored again.
The scalar and reference policies described in that folder are run afresh.
Table S72 uses BudgetBenchmarks/FixedResults. Compare with fixed_replication.
This is a separate retrospective comparison within the previously inspected
test families. The two primary searches never used their responses for fitting.

Tables S73 to S75 use StructuralDiagnostics/Results. The second command
verifies these tables in place without modifying them. The sensitivity
analysis holds the mechanical responses fixed, with no additional structural
solutions. See the two analysis folders for algorithms, units, software
versions, random seeds and resampling details.

## Candidate records and figure data

The design definitions in Records/TowerDesigns.json and Records/NewDesigns.json
contain 1,152 and 192 catalogue entries. Match entries by id to Design in
Results/MatchedDesign/candidates.csv and Records/ScreenRatios.csv. Dimensions
of member sections are in metres. Plate thicknesses with the suffix _mm are
in millimetres. The main catalogue contains the 768 search candidates and
the 384 fixed test candidates. NewDesigns contains the second search.

ScreenRatios.csv contains the original 16 normalized check results for
each design. Use Applicable to mask absent components. SourceStage runs
from zero (admission) through three (elastic instability). Observed refers
to the complete reference evaluation. During a search, expose responses
only through the first failed stage. A design passes when it meets the
input requirements and all applicable ratios are at most 1 + 1e-10.
The stage order for the main search is 1, 2, 3. The sensitivity analysis
also uses 1, 3, 2. FigureData gives the cost curves and classification
transitions. CommonPrefix and Transfer give matched prediction metrics.
PlateMechanism gives the capacity and demand contrasts for the two orders
of substitution. The vector drawing sources accompany the article separately.

## Switching scores at the first feasible design

From the same directory, run the following command with a fresh destination.

    python -B feedback_phase.py phase_replication

The outputs correspond to FeedbackPhase/runs.csv, summary.csv and paired.csv.
BinaryToFraction and FractionToBinary apply the new score to the entire
history at the first feasible return, including the initial observations. The 12 initial evaluations
are common to all four policies. Table 6 uses Group = All for Original
and NewFamilies. The fixed test comparison is reported in Section S20.
Indices are one-based row indices in the corresponding decision data file.
The bootstrap uses 10,000 paired samples, with seeds 96001 for the two
search pools and 97001 for the fixed test. Compare the policy rows by
task and seed. Values of 120 assigned on a miss are distinguished by the
hit indicator.

## Binary likelihood, exploration and structural evaluation time

For Table 6 and Section S22 use Python 3.12.16 with NumPy 2.3.5. Run the commands below from this directory with assertions enabled. Each output path must be new.

    python -B Robustness/robustness.py robustness_replication
    python -B FixedCharges/charges.py charge_replication
    python -B ConnectionStudy/interpret.py

Robustness/Results/summary.csv contains the nominal unrestricted policies and the sensitivity comparisons. Use Beta, BoltRatioMultiplier and LegReferenceMultiplier equal to one for the nominal comparison. Excess appears separately in BudgetBenchmarks/Results/summary.csv. The paired effect tables give left minus right. The stage results accumulate measured structural work up to rejection or acceptance. They exclude model fitting, selection and common preparation. These clocks differ from the main 20-start analysis.

## Fixed fees and certificate budgets

FixedCharges/Results gives the direct enumeration and the search trajectories for Proposition 2 and Section S23. The design-specific charge is quoted before selection and remains due if the design fails early. The charge budget does not impose a second query cap.

## Leg sizing and bolt forces

ConnectionStudy/Results provides the wall schedules by offset, mass and check ratios for 13 nominal and 52 modified towers under the same sources of loading. These runs are separate from the searches. The command above uses the public records to derive the local comparisons in Section S24. ConnectionStudy/README.md describes the independent reconstruction of bolt forces from member end actions and the inputs required to repeat the structural calculations.

## Rejection history and feasible leg schedules

Use Python 3.12.16 with NumPy 2.3.5, run from this directory with
assertions enabled and specify a new output directory.

    python -B design_diagnostics.py design_replication

Compare the three output files with those in DesignDiagnostics.
For the original 768 designs (728 admitted), runs.csv contains the 64
paired trajectories per switch in Section S22. At the first pass,
Rescore assigns violation fractions to all past rejections, Mixed keeps
their binary labels and Reset removes them from the fitted model. All
three retain the first pass, assign zero to passes and use fractions for
subsequent rejections. With one observation, Reset maximizes posterior
variance. All variants keep the 12 initial designs, exclude previously queried
designs and retain the incumbent when the model changes. Indices use the one-based Index column for Original in
Results/MatchedDesign/candidates.csv. The 728 admitted designs retain
their row indices from the 1,152 designs, so an index may exceed 768.

The summary.csv file also reports aggregate results for nominal DPOF, Fraction, Probit and
Binary trajectories from Robustness/Results/runs.csv. Counts at 30 and
120 queries include initialization. A miss contributes 120 to the first
optimum index. MeanExtraMassAt120_t averages the difference between
the incumbent and the catalogue minimum over all 64 starts in tonnes.

For Section S24, walls.csv intersects the three nearest-millimeter rounding
intervals. CommonScale equals one if LowerBound, which includes the 0.90
floor, is at most 1.25 and strictly below OpenUpperBound. The comparison
uses exact rational bounds before conversion to decimal values. Compatibility
with a common multiplier concerns the parameterization alone. Feasible
records the outcome of the structural checks.

## Structural calculations and selection under stage charges

The search trajectories and the original check ratios use members assigned to their own panels for the wind projection. The complete union in Section S25 is a separate structural comparison. Run each additional calculation from this directory with a new output folder.

- FatigueReference/README.md describes the static unit moments and the recovery of the three nominal fatigue demands from aggregated branch coefficients in Section S2.4.
- ProjectionGeometry/README.md explains the member projections and the two area definitions in Sections S2.1 and S25.
- WindResponse/README.md gives the structural comparison under the alternative projected areas. Table S80 concerns wind added to the lattice and transition.
- ScoreComparisons/README.md describes the rejection scores, history comparisons and sensitivity of the loss decomposition in Section S26 and Tables S81 and S82.
- StageCharges/README.md gives the tariffs, budgets and trajectory fields for Proposition 3, Table 10 and Table S83.
