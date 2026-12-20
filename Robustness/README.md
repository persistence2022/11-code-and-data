# Feedback, exploration and structural screening

## Reproduction

Keep this directory beside BudgetBenchmarks, FeedbackPhase, Results,
StructuralDiagnostics and Code in the data archive. From this directory,
use Python 3.12.16 with NumPy 2.3.5 and a fresh output path. Leave
assertions enabled.

    python -B robustness.py replication

The six CSV files in replication correspond to the six files in Results
under this directory. The computation uses the covariance, scalar regression,
stage evaluator, numerical MAT reader and query metrics of
BudgetBenchmarks/benchmark.py. The reader uses Code/Analysis/Audit.
The benchmark requests one BLAS thread. Close ties in the ranking can
depend on numerical libraries.

## Comparisons

The unit of pairing is the 12-design starting sequence within a catalogue.
Read the one-based indices in FeedbackPhase/runs.csv, with seeds 86001
through 86064 for Original and NewFamilies, and 87001 through 87064 for
FixedTest. The latter is a separate retrospective search of the fixed test
families. Rows use Results/MatchedDesign/candidates.csv and
Results/DecisionData. The fixed test and the original search refer to
different subsets of Original.mat. Models are reinitialized for every run.
All input scaling and kernel computations use the eligible rows of the
current catalogue only.

Each start includes 12 queries in the total cap of 120. A selector may
then choose any untested design lighter than the current feasible incumbent
by more than 1e-7 kg. Ties use mass, then identifier. Selection stops
at 120 queries or when no candidate remains. The evaluator returns a
pass or a rejection through the first failing stage. Fraction also uses
the fraction of violated applicable checks in that stage. A pass has
score zero. The minimum, complete reference outcomes and stage times
are used for scoring, outside the selector.

- Binary and Fraction use the scalar regression and standardization
  specified in BudgetBenchmarks. BinaryToFraction and FractionToBinary
  change the ranking target after the first pass. Both models process
  every observed result, including the common initialization, as in
  feedback_phase.py.
- Probit uses a binary Gaussian process classifier with the same kernel
  and a zero prior mean. Write y = +1 for rejection and -1 for a pass.
  The likelihood is Phi(y f) with Phi the standard normal CDF. This
  classifier accepts a sequence of observations from only one class.
- Mass, UpdatedARD and DPOF are the unrestricted 120-query orders in
  Results/CertificatePolicy/order.csv for Original and NewFamilies.
  These policies are scored at nominal settings. They use their own
  selection rules. The script checks the shared initialization and
  replays the stored orders without refitting the models.

### Online classification and selection

After each observed class, the classifier uses a Gaussian with the
first two moments of the current Gaussian weighted by the probit
likelihood. For mean m, covariance V and queried index i, calculate

    s = sqrt(1 + V[i,i])
    z = y m[i] / s
    h = phi(z) / Phi(z)
    u = V[:,i] / s
    m_new = m + y h u
    V_new = V - h (h + z) u u^T

Here phi is the standard normal density. The implementation retains
successive rank-one reductions of V. An arithmetic check compares this
representation with dense updates on a small block of each kernel.

For all five feedback policies, minimize the posterior mean minus beta
times the latent standard deviation, using a variance floor of 1e-10.
The means and variances for Probit refer to its latent rejection score.
For the regression policies they refer to the standardized target.
A common coefficient gives the same form of acquisition across models.
The two latent scales differ. The nominal coefficient is one.

### Sensitivity design

At nominal check thresholds, beta takes 0.25, 0.5, 1, 2 and 4. At beta
one, the seven mechanical settings per catalogue follow
StructuralDiagnostics/Results/selection.csv. BoltRatioMultiplier scales
the flange bolt ratio at check 11. LegReferenceMultiplier scales the
leg fatigue reference, so check 8 is divided by that multiplier. These
are fixed-response changes to the decision criteria. The calculation
retains geometry, mass, loads and previously computed mechanical
responses. All five feedback policies use the corresponding pass labels
and scores. Each resulting feasible count and minimum is compared
with the selection table. The two series intersect at the nominal
setting, which appears once per policy and start. There are 11
settings for each of the five feedback policies per catalogue, plus
three nominal reference methods in each of the two search pools.

## Results

- runs.csv gives one trajectory per row. Indices use the original
  one-based Index column. Each nominal trajectory of the four regression
  rules is compared with its equivalent in FeedbackPhase. FirstPass
  and FirstOptimum are one-based query positions with misses set to 120.
  Passes, Hits and Certificates are indicators of a feasible return,
  discovery of the minimum and proof of its optimality, respectively.
  Queries counts completed designs. Area is mean loss before each query
  through the cap, carrying forward the last outcome on early termination.
  Loss equals one until a feasible return, then one minus the minimum
  mass divided by the incumbent mass.
- stage_runs.csv evaluates nominal paths at 300, 600, 900 and 1200
  seconds of structural checks. Charge the measured stage times in
  S.stageCosts, columns 2 to 4, from stage 1 through the first failure
  or stage 3. Exclude stage 0, feature preparation and model selection.
  This axis measures cumulative checking work only. Count a result at
  completion if cumulative time is at most Budget_s. FirstPass_s and
  FirstOptimum_s assign Budget_s on misses. Completed is the number of
  returned evaluations. Area integrates the same stepwise loss over
  time and divides by Budget_s. Exhausted flags a path that ran out of
  120 queries without certification before the time limit. Terminal
  loss is carried to the time limit.
- summary.csv and stage_summary.csv total the event indicators across
  64 starts and average the other metrics. Exhausted is a count.
- paired.csv and stage_paired.csv report mean left minus right
  differences. Indicator contrasts are differences in proportions.
  Lower, Tied and Higher count paired starts. Lower95 and Upper95
  are pointwise percentile limits with linear interpolation, using
  10,000 paired bootstrap samples of 64 starts. The same draw indices
  apply within a catalogue. The generator is NumPy PCG64 with seed 96001
  for Original and NewFamilies and 97001 for FixedTest. Intervals
  describe starting-sequence variability on a fixed catalogue without
  adjustment for multiple comparisons.

