# Leg sizing and flange screening

## Experimental grid

The three sets are Original, FixedTest and NewFamilies. Within each set
we selected the lightest passing design, the lightest passing design other
than X1, the passing design closest to the flange interaction limit, and,
among designs failing the flange bolt check alone, the one nearest its
limit and the lightest one. Two selections coincide in each of FixedTest
and NewFamilies. The resulting 13 anchors each have five offsets in
millimetres, giving 52 new wall schedules plus 13 repeat solutions.
The same offset applies to all four legs at every level. The grid is
local to these selected geometries and uses the original load sources.
The grid did not enter the catalogue searches.

## Public analysis

From the ConnectionStudy directory run the following command with
assertions enabled. The summary uses Python 3.12.16 and its standard
library. The command reads only the supplied data.

    python -B interpret.py

To save individual outcomes, pass the input directory and a new target.

    python -B interpret.py Results decisions

The script derives the anchors from Results/MatchedDesign/candidates.csv
in the parent directory and Records/ScreenRatios.csv. It checks mass
changes using Records/TowerDesigns.json and Records/NewDesigns.json.
For a segment of length L, outside diameter D and original wall t, the
mass change across four legs is 4 rho pi L h (D - 2t - h), where h is
the signed wall increment in metres and rho is 7850 kg/m³. The 81.9 m
lattice follows the panel elevations and power law for diameter used in
the article. The nominal rows use the same 16 check definitions.

Results/walls.csv contains one row per solution. Anchor is the original
design, Offset_mm is the thickness change, Mass_kg is the lattice and
plate mass, and Flanges counts leg splices. Remaining columns are the
dimensionless ratios in Records/ScreenRatios.csv. Absent X1 crossbars
have zero fatigue demand. The acceptance tolerance is 1e-10 above unity.
Results/rings.csv uses the same row keys. EndCasePairs counts the product
of splice locations and ultimate combinations before deduplication.
RingEnvelope uses separate continuous peaks for bolt tension and shear.
SameBolt evaluates the interaction at the same angular position for each
of 32 bolts and takes the largest value across bolts, splices and cases.
The flange interaction in walls.csv determines the reported decisions.

## Structural recalculation

MATLAB R2024b requires the authorised structural archive with the
original computation library and industrial inputs. Run wall_study from
this directory with the extracted archive root and a new private output
path. Leave the public Records directory next to ConnectionStudy.
The calculation uses the four stages, a rotational stiffness multiplier
of one and two numerical threads. An optional third argument selects
indices from 1 to 65 in the order of walls.csv. Use disjoint indices
for separate processes. Each index has a dedicated output directory.

    wall_study(archiveRoot, privateOutput)

Raw outputs include models and end actions. Keep them in the private
working area. Using Python 3.12.16 and NumPy 2.3.5, substitute paths for
the private calculation directory and a new summary directory below.

    python -B ring.py privateOutput summaries
    python -B interpret.py summaries decisions_from_solves

The ring calculation solves equilibrium for 32 equal-stiffness positions
with a 540 mm radius about the local member axis. The first position lies
on the positive local y axis. The signed normal forces satisfy axial force
and two bending moments before truncation and application of the prying
factor. The vector shear forces satisfy two transverse forces and torsion.
The minimum-norm solution uses the Moore–Penrose inverse. For the normal
forces the continuous maximum is the mean plus the first harmonic
amplitude. For shear, adding the magnitude of the mean vector to the
amplitude of the rotating component gives the separate maximum. The
interaction combines the positive normal peak multiplied by 1.1 and
divided by 0.8 P with the shear peak divided by 0.9 mu P. Here P is
355 kN and mu is 0.35 for one slip plane. The same-bolt comparison uses
identical factors and evaluates both terms at each discrete location.
All member end actions come from the same structural analysis.
