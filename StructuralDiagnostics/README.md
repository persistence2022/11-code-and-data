# Structural diagnostics for the finite tower catalogues

These retrospective checks use the derived responses already supplied with the
study. They leave the reference catalogues, trial histories and reported search
targets unchanged. They require Python 3.9 or later and its standard library.

## Reproduce the tables

Keep this folder directly under the directory containing Code and Results.
From that parent directory run

    python -B StructuralDiagnostics/structural_diagnostics.py

This checks all five tables in StructuralDiagnostics/Results without changing
files. To create a fresh set of tables, supply a new directory, for example

    python -B StructuralDiagnostics/structural_diagnostics.py diagnostics_run_01

The script uses Code/Analysis/Audit/matv5_numeric.py to read the C and S fields
of Results/DecisionData/Original.mat and Results/DecisionData/NewFamilies.mat.
The one-based Index in Results/MatchedDesign/candidates.csv points to a row
within the corresponding MAT file. Original and FixedTest refer to disjoint
subsets of the first file, with 768 and 384 designs. NewFamilies contains 192
designs from the second file. The script verifies membership, mass, plate
ratios, the maximum of the other checks and nominal outcomes before computing
the tables. It excludes inapplicable entries. Screen numbers follow the 16
checks in the supplementary information. A ratio at or below T = 1 + 1e-10
passes. Values are exported to 12 significant digits after classification.

## Selection and sensitivity

selection.csv lists the count of feasible designs and distinct families with
a feasible design, the lightest feasible design, its mass in metric tonnes,
the largest applicable ratio and the corresponding screen number(s) within
1e-10 of the maximum. The coefficient b multiplies flange-bolt utilization
(screen 11) and f multiplies the nominal leg fatigue reference strength, so
the adjusted ratios are b times r11 and r8 divided by f. All other checks,
masses and computed actions stay fixed. The positive factors probe sensitivity.
They have no probabilistic interpretation or calibration to measurement error.

bounds.csv gives the exact two-factor selection boundary for these fixed
response tables. Consider the candidates passing every applicable check
except possibly 8 and 11. Define B_i = T / r11_i and F_i = r8_i / T.
Candidate i passes if and only if b <= B_i and f >= F_i. For the isolated
nominal minimum j, define

    own = min(B_j - 1, 1 - F_j)
    entry = min over lighter i of max(0, 1 - B_i, F_i - 1)
    radius = min(own, entry)

The minimum in entry ranges over the same prefiltered candidates at least
the mass tolerance below j (strict difference greater than 1e-7 kg).
The empty minimum is positive infinity. The code checks that no other design
lies within the mass tolerance of j. Within the box |b-1| <= d, |f-1| <= d
with 0 <= d < 1, the least favourable corner for j is (1+d, 1-d).
The most favourable corner for any lighter alternative is (1-d, 1+d).
Thus radius is the supremum of the box half-widths for which j stays
optimal everywhere. Equality at the boundary is safe only if own < entry.
NearestLighter gives the first lighter entrant at the favourable corner,
breaking simultaneous entries by mass and then identifier. This design
need not replace j when j fails at the opposite corner. The script checks
both corners immediately above and below each reported boundary. These
results apply to the stored scores and cannot replace joint calibration
or a new finite-element calculation.

## Stopping order and paired forms

order.csv counts rejections by physical stage number for each evaluation
order. Read Rejected2 as failures at the connection and fatigue stage even
when stability (stage 3) is evaluated first. MeanSecondsPerEligible is
the arithmetic mean across all input-admitted designs of the stored costs
of stages reached through first rejection or completion. The calculation
holds each incremental cost fixed. It excludes stage 0, model fitting and
selection. The alternative sequence is an accounting exercise only. Real
runtime and adaptive search trajectories may change if the order changes.

rejections.csv covers designs first rejected at stage 2 in the original
order. The counts distinguish single and multiple violations, and passing
and failing applicable labels in that stage. These are counts across the
catalogue, independent of how often a policy visits a design.

forms.csv pairs X1 and X3 at the same family and plate package if both
clear input screening. The mass difference is X3 minus X1 in metric tonnes.
AllOriginal pools the two descriptive subsets of the initial catalogue.
X1 has no rings. The contrast uses the sampled member sizes in each family
and does not reoptimize sizes by bracing form. FixedTest supplies no training labels to either main search. A separate
retrospective replay in BudgetBenchmarks/holdout.py uses only this set. NewFamilies contains no X3 designs.
