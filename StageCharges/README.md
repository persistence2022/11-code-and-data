# Evaluation fees by stage

Run from Data and Code using Python 3.12.16 and NumPy 2.3.5. Choose a new destination and keep assertions enabled.

    python -B StageCharges/stage.py staged_output

Compare the three CSVs with StageCharges/Results. The inputs are the rows of Results/MatchedDesign/candidates.csv, the twelve common starting designs from Results/CertificatePolicy/order.csv and the stage prices, design features, applicable checks and responses from Results/DecisionData. One credit represents one tenth of a pilot second. Cumulative stage charges for each form are rounded to the nearest credit, with a half rounded up. A pass and a rejection in the last stage incur the full fee. This is a tariff experiment. Actual execution times are analyzed separately.

## Decision rules

All policies pay for each completed stage and stop at the first failed stage of a query. No refund is available. The three learned rules minimize the same Fraction acquisition score over different permitted designs. Free considers any design with an affordable first stage. Quote uses the full fee for the fixed-charge reserve calculation, then pays the realized stage fees. Stage uses Proposition 3, including the possibility of failure at any stage. Mass takes the lightest active design. The budget is a percentage of the sum of full fees over admitted designs, rounded up to a whole credit. The guarantee applies to funds left after the twelve initial queries.

Stage scans active designs in ascending mass order. Bit k of sums indicates that k credits can pay for a rejection of every preceding design. The initial integer 1 represents a zero-cost empty set. A left shift adds a fee. The mask removes costs above the balance. The variable high is the largest affordable cost of a proof ending in a pass before the proposed design, or −1 if none exists. If no earlier proof fits, a design can start whenever its first stage fits. Otherwise its full fee plus high must fit. The set is recomputed after each completed query. No unqueried outcome is used in this calculation.

## Files

- tariffs.csv gives cumulative charges through stages 1, 2 and 3.
- selections.csv lists each trajectory. CompletedIndices contains one-based design indices within each set. PartialIndex identifies a query terminated before a decision because a subsequent fee was unaffordable, or zero if there was none. Spent includes completed stages of any interrupted query. MinimumCharge covers the union of initial designs and the mandatory prefix at realized charges. Attainable indicates whether this cost fits the cap. Found and Certified are separate binary outcomes.
- summary.csv lists event counts and mean capped costs by budget and rule over 64 starts. DiscoveryCapped and CertificateCapped assign the cap to a missed event. Interrupted counts starts ending in a partially completed query.

The search code uses the fixed catalogue responses. Section S27 gives the tariff model and Table 10 of the article compares outcomes.
