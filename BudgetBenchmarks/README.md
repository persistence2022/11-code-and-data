# Scalar feedback and query-budget benchmarks

These are retrospective comparisons on two fixed tower catalogues. The grid
of caps uses only the number of eligible candidates. It was chosen for a
sensitivity analysis after inspecting the original results. It is not a new
prospective test or an independent sample of towers.

## Reproduction

Keep this directory next to Code and Results in the distributed data and
code archive. From BudgetBenchmarks, run the command below in Python 3.10
or later with NumPy 2.x. The output directory must be new. Leave assertions
enabled. No finite-element program, MATLAB installation or raw loads are
required. The reference execution used Python 3.12 and NumPy 2.3.5.

    python -B benchmark.py replication

Compare the three CSV files in replication with those in Results under this
directory. Numerical linear algebra and close score ties can depend on the
implementation. The code requests single-threaded BLAS before importing NumPy.

## Experiment

The public inputs are in the parent directory under Results.

- MatchedDesign/candidates.csv supplies the eligible set, identifiers, masses,
  forms and reference labels. Fixed-test rows are excluded.
- DecisionData/Original.mat and DecisionData/NewFamilies.mat supply the 49
  known features, applicability masks, stages and response tables. The reader
  is Code/Analysis/Audit/matv5_numeric.py. MAT rows match the one-based Index
  in the candidate table.
- CertificatePolicy/order.csv supplies the 12 shared initial selections for
  each of the 64 seeds from 86001 to 86064. At caps already in this file,
  UpdatedARD and DPOF, with and without the prefix, are re-scored from those
  saved orders. No refitting of those original methods is implied. The new
  methods below select every subsequent design afresh. Each seed's initial
  IDs are checked against all the corresponding saved histories.

Each query counts once, including every initialization query. Eligibility
is fixed before selection. At each query the oracle reads applicable
ratios through the first stage with a ratio above 1 + 1e-10. A pass requires
completion. In the standard order the oracle checks stages 1, 2, then 3.
For policies ending in 132 the order is 1, 3, then 2. This second experiment
uses the archived full structural responses to simulate a different
information sequence at 120 queries. It does not measure execution times.
The selector receives a pass flag and, if needed, one scalar. The fully
evaluated catalogue optimum is used for scoring only.

After the initial sample, candidates must be untested and lighter than any
incumbent by more than 1e-7 kg. The run stops at the cap or when there are
no such candidates. The suffix Prefix restricts the next choice to the
lightest active designs that fit the remaining query count, including the
current slot. Ties in mass use the design identifier. No posterior is used
to reject a candidate. The query caps are the ceilings of 10%, 20%, 30%,
40% and 60% of the 728 or 184 eligible designs, plus 120 in both pools and
the previously studied outcome-dependent caps of 214 or 65. Paths whose
selection does not depend on the cap are truncated at each checkpoint.

## New selection rules

Mass chooses the lightest active design. ReversePrefix selects the heaviest
in the current prefix. RandomPrefix samples uniformly within it using
NumPy PCG64 with the start seed plus 100000, reset at each cap.

Binary, Fraction and Excess fit the same scalar Gaussian process regression
model. Each queried candidate supplies exactly one target from the first
query onward, including initialization. A pass gives zero. For a rejection
the targets are as follows.

- Binary gives one.
- Fraction gives the number of violations divided by the number of applicable
  checks in the rejecting stage.
- Excess gives 1 - 1/r where r is the largest applicable ratio in that stage.

The targets are ranking signals. Binary is fitted by regression, and its
predictions are not interpreted as calibrated probabilities. These contrasts
compare entire trajectories under alternative scalar encodings, including
differences in acquired observations. They do not isolate terms in the
original multivariate acquisition rule.

For each task, column means and sample standard deviations use all eligible
input vectors, including unqueried inputs. Standard deviations below 1e-12
are replaced by one. Let d be Euclidean distance between standardized
vectors divided by 7. With t = sqrt(5) d, the kernel is
(1 + t + t^2/3) exp(-t) with a multiplier exp(-1) for different bracing
forms. The normalized observation noise SD is 0.03 and the training
diagonal includes jitter 1e-10. At each decision, targets are centered at
the observed mean and divided by the greater of their sample SD and 0.1.
The chosen candidate minimizes the posterior mean minus one latent SD
in these standardized units. The latent variance floor is 1e-10. Exact
score ties are broken by mass and identifier. All model settings are fixed.
No elapsed-time cost, separate exploration schedule or per-check regression
enters the new scalar policies.

The implementation accumulates uncentered posterior means for the actual
targets and for the constant vector of ones with rank-one conditioning.
Linearity gives the posterior mean for centered and rescaled targets at each
step. A direct linear solve checks the recursion at the first learned decision
for seed 86001 in both tasks and both stage orders. Other assertions test
the reference masses, masks, pass labels, all original Mass orders, order
invariance for Binary and the exact certificate condition for new prefix rules.

## Outputs and interpretation

- summary.csv reports counts of feasible returns, optimum returns and
  certificates among 64 starts, followed by means of the four run metrics.
- runs.csv gives the corresponding indicators and metrics for each start.
  FirstPass and FirstOptimum are one-based query indices with a miss assigned
  the cap. The separate indicators distinguish misses from events at the cap.
  Queries counts calls through stopping. It is time to certification only
  for runs with a certificate. Area is the mean pre-query loss through the
  cap, extending the terminal loss to the cap. Loss equals one until the
  first feasible design and 1 - optimum mass / incumbent mass thereafter.
- paired.csv gives left minus right mean differences and pointwise percentile
  intervals using 10000 paired bootstrap samples of 64 starts. PCG64 seed
  96001 generates the resample indices, shared across contrasts. NumPy uses
  linear interpolation at percentiles 2.5 and 97.5. Lower, Tied and Higher
  count paired starts by the sign of the difference. Recorded trajectories
  can share prefixes or coincide across caps. These intervals describe start
  variation on a fixed catalogue and have no multiplicity adjustment.

## Separate fixed-test replay

    python -B holdout.py new_fixed_results

Compare with FixedResults. This separate, retrospective exercise treats the
previously inspected fixed-test designs as their own catalogue. It does not
update the models or conclusions of the original held-out prediction tests.
Only the 324 eligible fixed-test candidates supply features and labels. No
source, adaptation or other search rows enter standardization or regression.
Each of seeds 87001 through 87064 supplies 12 equally probable draws without
replacement from the mass-then-ID sorted eligible list using NumPy PCG64.
There is no additional balancing by family, form or plate package. These
starts are paired across policies within the fixed-test replay only.
The cap is 120. The standard stage order is used. The three scalar policies
are unrestricted by any prefix. Mass, ReversePrefix and RandomPrefix provide
reference orders. The paired bootstrap uses seed 97001. Different initial
sampling and candidate sets preclude paired comparisons across catalogues.
