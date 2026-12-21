# Fatigue reference for the upright X3 geometry

This example separates the elastic transformation of unit moments from the spectral damage calculation in Section S2.4. Dimensions follow Xiong et al., Journal of Constructional Steel Research 214 (2024) 108492, Section 3.1 and Figures 3–4, https://doi.org/10.1016/j.jcsr.2024.108492.

## Public calculation

Use Python 3.12 and NumPy 2.3.5. From the Data and Code folder, select a new output path and run

    python -B FatigueReference/unit_moments.py x3_calculation

The script assembles a static model of the lower structure from the published dimensions. It uses one straight, prismatic Euler–Bernoulli element per physical piece and statically condenses the released local y rotation at each brace or crossbar end attached to a leg. The X intersections remain continuous. Four fully restrained supports carry the lattice. The transition ties its four upper corners to the moment application point at 87.5 m. The unloaded upper tube can undergo the same rigid motion in each static case.

The three input moment vectors in global coordinates are (0, 1, 0), (−1/√2, 1/√2, 0) and (0, 0, 1) N m. Normal stress is maximized independently around the circumference at each end of a piece. In the absence of member loading, axial force is constant and the bending moment vector varies linearly, so its maximum norm occurs at an end. The output unit_moments.csv gives the 224 pieces in panel order from the base. Each panel has eight leg segments, sixteen half diagonals and eight half crossbars. At each level the first leg lies at 45° in plan and the remaining legs follow counterclockwise. Eight leg segments precede the four sets of six face members. Each face connects its central intersection to the two lower and two upper corners, then to the two leg midpoints. The three coefficients are in Pa per N m. The file moment_comparison.csv summarizes differences from the subdivided beam assembly in beam_unit_moments.csv.

The second calculation uses branch_coefficients.csv. For the controlling piece and bending orientation of each group, A and B sum the cubic and quintic damage contributions of both channels before division by the corresponding powers of the trial strength. The column names Cubic_MPa3 and Quintic_MPa5 give the units. At the original solution the combined damage is

    D(F) = A / F³ + B / F⁵

The script bisects this strictly decreasing expression to recover F in MPa at D = 0.5. The branch partition is fixed at the original solution. The resulting group_demands.csv reproduces the three normalization constants from the aggregated coefficients. Changes to geometry, spectra or damage target require reassigning cycles at the knee in the full calculation. The unit response calculation uses only geometry and material properties. The supplied coefficients already incorporate spectral processing.

## Results of the subdivided beam calculation

- beam_unit_moments.csv contains the peak normal stress influences for each physical piece at a 2 m lattice element length limit.
- panel_demands.csv gives the largest required strength of each member group in each panel. ControllingPiece is one maximizer for Required_MPa. Ties can occur by symmetry.
- mesh_demands.csv gives group maxima for 2 m and 1 m element limits. Panel identifies the controlling panel for Required_MPa.
- Required_MPa combines the two channel peaks on each piece before maximizing over pieces. CommonEnd_MPa combines the two channels at a common element end before taking the maximum over all ends. Each channel retains its own circumferential peak in both calculations. The two columns can have different controlling locations.
- branch_coefficients.csv uses the 2 m model. FAT_MY_045 identifies bending at 45°, combined with the vertical-axis moment channel.

## Calculation from the full input set

With MATLAB R2024b, provide the folder containing the original parameters.json, upper_reference_module.json and configuration.json as inputFolder. The latter contains the processed spectra. Choose a new output folder. From Data and Code run

    addpath('FatigueReference')
    evaluate_reference(inputFolder, 'x3_full_calculation')

This creates the four numerical input tables listed above. The calculation uses the three pure moments, zero gravity and no distributed loading. It evaluates the two spectral damage terms with the cycle assignments updated at each trial strength.