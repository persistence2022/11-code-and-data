# Fixed evaluation charges

From the Data and Code directory run the following command with Python and NumPy as specified in the parent README. The destination must be new.

    python -B FixedCharges/charges.py priced_output

The procedure reads the two design catalogues, their stage data and the starting sequences used for certification. It computes the three-stage sum for each bracing form from C.PilotStageCost and rounds it to the nearest millisecond. Each millisecond in this sum is one credit. Every evaluation including an early rejection costs the full quoted number of credits. These charges model fixed fees. They differ from elapsed time and from the measured structural stage costs. Each budget is the stated percentage of all admitted charges, rounded up to a whole credit. The 12 common initial evaluations count against it.

Mass always takes the lightest active tower, stopping when its quote exceeds the balance. Unrestricted minimizes the Fraction acquisition score among affordable candidates. Prefix minimizes it over the longest affordable initial segment in ascending mass order. Reserve admits this segment and any other candidate affordable with the balance after reserving the entire segment. All three fitted rules use the kernel and scores in BudgetBenchmarks. An exact pass eliminates candidates that cannot improve on the incumbent.

In runs.csv, Indices gives the one-based queries within the corresponding response file. MinimumCost is the combined charge of the initialization and the mandatory set, counting each design once. Reachable compares this value with the cap. Hit and Certified denote discovery and proof. CappedDiscovery is the total charge through first discovery or the cap if missed. Spent is the charge through termination. OutsidePrefix counts post-initial choices beyond the affordable segment. In summary.csv, StartsOutside counts trajectories with at least one such choice and TotalOutside counts all such choices. Each row summarizes the same 64 paired starts within one catalogue.

The finite enumeration considers each price vector of length one through six over {1,2,3} and every integer balance from the first charge to the total charge. Each index represents a separate mass rank. An action preserves reachability if its union with each affordable mandatory set is affordable. ExpandedSets counts states allowing an action beyond the affordable segment.
