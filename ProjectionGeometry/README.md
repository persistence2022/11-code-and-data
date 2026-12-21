# Projection of lattice members by elevation band

Use Python 3.12.16 from the Data and Code directory and choose a new output folder.

    python -B ProjectionGeometry/projection.py . --out projection_output

The inputs are Records/TowerDesigns.json, Records/NewDesigns.json and Results/MatchedDesign/candidates.csv. Within each eligible family and topology the four plate packages have identical member silhouettes. B00 represents these four packages for geometry alone. The free-standing, equal-height panels span 0 to 81.9 m. The four corners start at 45 degrees in plan. A member projects as a rectangle of width equal to its outside diameter without end caps. Projections shorter than 1e-10 m are omitted.

The PanelOnly calculation clips the union of the members assigned to each panel to that panel's band. FullUnion clips the union of all rectangles intersecting the band. The integration subdivides each height interval at vertices and crossings of projected edges. Between adjacent events the union width is piecewise affine with no further change in edge ordering. Its midpoint value times the subinterval height gives the area. This is an independent realization of the geometry in Sections S2.1 and S25.

- Results/panels.csv gives 4,974 panel records. Panel numbers increase from the base. Subscripts 0 and 1 denote PanelOnly and FullUnion, respectively. Mu is the interpolated directional shape coefficient including the factor 0.8. PanelForceDeltaPct is the relative change in the product of projected area and Mu, holding all other pressure factors fixed.
- Results/areas.csv gives the sums over lattice panels for 309 admitted family and topology combinations at two azimuths. Each percentage change is 100 times the ratio of the alternative to the original quantity minus 100.
- Results/summary.csv aggregates the 618 geometry and azimuth pairs by topology. MaxPanelForceDeltaPct refers to a single panel. WindResponse supplies force and moment comparisons for selected complete designs, which include package-dependent modal effects.
