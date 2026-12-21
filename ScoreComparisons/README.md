# Rejection scores and the use of earlier observations

## Reproduction

Run this command from the Data and Code directory in Python 3.12.16
with NumPy 2.3.5. Use a new destination and leave assertions enabled.

    python -B ScoreComparisons/score_comparisons.py score_replication

The eight output files correspond to the CSV files in
ScoreComparisons/Results. The script locates Data and Code relative to
its own path. If the script is moved, supply the location with
`--data "path/to/Data and Code"` after the destination.

## Search design

Each task has 64 paired starts and a cap of 120 queries. Read the first
12 one-based indices for each start from FeedbackPhase/runs.csv.
Original and NewFamilies use seeds 86001 to 86064. FixedTest uses
87001 to 87064 and forms a separate retrospective catalogue. Match
Task to Set and the indices to Index in Results/MatchedDesign/candidates.csv.
Original and FixedTest use separate rows of Results/DecisionData/Original.mat.
NewFamilies uses NewFamilies.mat. The 16 checks in Records/ScreenRatios.csv
can be matched by Design and Name.

The regression and selection routines use BudgetBenchmarks/benchmark.py,
Robustness/robustness.py and design_diagnostics.py. The 49 features,
covariance, tie rules and target scaling follow BudgetBenchmarks/README.md.
The exploration coefficient is one. Each trajectory starts with a fresh
model. The 12 initial designs count toward the budget. After initialization,
the active set contains untested candidates lighter than the incumbent by
more than 1e-7 kg. A query returns the applicable checks through the first
failed stage in order 1, 2, 3. The critical ratio is 1 + 1e-10. Complete
responses and the optimal mass supply the reference outcomes for evaluation.

BoltRatioMultiplier is one in the nominal tasks. In the additional
Original comparison the flange bolt ratio is multiplied by 1.05 before
evaluating the checks. Geometry, masses, loads and structural responses
remain fixed. The feasible set and the lightest feasible design are
determined separately under this condition.

## Scoring and history

For each fixed score, a pass receives zero. For a rejection, let k be
the number of violated checks and n the number of applicable checks at
the first failed stage.

- Fraction uses k/n.
- Count uses k.
- CountOverNine uses k/9 at every stage. Nine is the maximum number of
  applicable checks in the second stage. A fixed divisor controls the
  scale separately from variation in n.
- PlatesTogether uses a single indicator for failure of either the gusset
  central plate or the cover plates. In stage 2 the denominator is n − 1
  and the numerator is k minus one if both checks fail, or k otherwise.
  In the other stages the score is k/n.
- ThreeGroups gives each of fatigue, flange and gusset checks one vote.
  The second-stage score equals the number of groups containing a violation
  divided by three. The other stages use k/n. Fatigue covers leg, brace and
  crossbar checks where applicable. Flange covers bolt interaction, plate
  bending and plate shear. Gusset covers bolts, central plate and covers.

The three history policies use binary rejection scores until the first
pass. All use zero for passes and Fraction for subsequent rejections.
Rescore converts earlier binary scores to Fraction. Reset retains only
observations from the first pass onward for fitting. With one observation
it selects maximum latent variance. Mixed retains the earlier binary
labels. All three policies preserve the incumbent, exclude tested designs
and complete the same initial 12 queries even if the first pass occurs
during initialization. Policy names refer to the entire run.

## Search tables

- scores.csv contains the nominal or perturbed first failed stage and
  the five scores for every admitted design. A pass is encoded by zeros
  in FailedStage, Violations and FailedStageApplicable.
- composition.csv gives counts among admitted designs. LargestFeasibleFamily
  counts feasible designs in the family with the most passes. Mass_t is
  the mass of the lightest feasible design in tonnes. Mandatory counts
  that design and all lighter admitted designs. Fail1 to Fail3 count first
  rejections. Fail2With8 and Fail2With9 split Fail2 by n. FourCheckFalsePasses
  counts rejected designs that meet the leg fatigue, flange bolt, gusset
  central plate and gusset cover criteria together. This descriptive
  comparison uses the complete response table.
- runs.csv gives one record per start. Passes, Hits and Certificates are
  indicators for a feasible return, discovery of the minimum and proof,
  respectively. FirstPass and FirstOptimum are one-based query indices,
  set to 120 on a miss. Queries counts the evaluations performed. Indices
  lists the candidate indices in order. Area averages the loss before
  each query, extending terminal loss to the cap. Loss equals one until
  the first pass and then one minus the optimal mass divided by the
  lightest feasible mass found so far.
- summary.csv totals the counts by start and reports mean first pass,
  mean capped first optimum and mean query loss area. HitsBy30 and
  HitsBy120 count discoveries through the indicated queries.
- paired.csv reports differences in capped first optimum, left minus right.
  Each row uses 10,000 paired bootstrap resamples of 64 starts with
  replacement. NumPy PCG64 with seed 99917 supplies a common draw matrix
  in ascending seed order. Lower95 and Upper95 are the 2.5th and 97.5th
  percentiles with linear interpolation. Earlier, Tied and Later count
  negative, zero and positive differences. The pointwise intervals describe
  variation over starts within each task without multiplicity adjustment.
- scaling.csv compares the complete selection orders for Count and
  CountOverNine. When they first differ, the two sample standard deviations
  use the observations before that query. The regression scale is the
  greater of the sample standard deviation and 0.1. Blanks indicate equal
  orders throughout the run.

## Time contrasts

The time comparison uses the 20 Original seeds 83001 to 83020, separately
from the 64-start searches. Read OriginalQueryEquivalent_s, HasFeasible
and Loss in Records/FigureData/h2_all_completed_curves.csv. Query results
take effect at completion. The time integral uses the constant incumbent
loss between returns. Divide this integral through 2,700 query-equivalent
seconds by 2,700. Waiting contributes the time to first feasibility,
capped at 2,700, divided by 2,700. The remainder gives the contribution
after feasibility. The primary endpoint is loss at 1,800 query-equivalent
seconds. Results/Discovery/discovery_by_seed.csv contains the corresponding
primary endpoint and area for each policy and seed.

- time_pairs.csv gives UpdatedARD minus FrozenARD within each seed for
  normalized loss area, waiting, subsequent loss and the primary endpoint.
- time_sensitivity.csv reports means over all pairs (OmittedSeed = None)
  and after omitting each seed in turn. WaitShare is the mean waiting
  difference divided by the mean area difference for the same retained
  pairs. The omission rows measure sensitivity of this decomposition.
