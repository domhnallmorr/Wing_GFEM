# M01 | Wing mass model

[Assumptions](assumptions.json) · [State totals](states.csv) · [Mass ledger](ledger.csv) · [Tank geometry](tank_bays.csv) · [Right distributed mass](right_bays.csv)

![Right wing mass distribution](overview.png)

M01 covers the P04 wing boxes, engines and pylons, retracted main gear, secondary structure, wing systems and wing fuel. The pair totals are partial aircraft masses. This stage creates no forces or GFEM inputs.

## Current assumptions

- The [P04 volume ledger](../GFEM/M01L/P04/mass/README.md) supplies 19,530 element masses and centroids per side. The model retains the local inertia of each bay by combining its element centres as point masses. The elements' own internal inertia is neglected. Do not duplicate structural density in any later solver transfer.
- Each engine including its pylon is 3,000 kg per the project plan. The provisional right CG is 1,500 mm forward and 1,200 mm below the midpoint of the [Front7 and Front8 references](../GFEM/frozen/I02/interfaces.csv). This is a mass location only. Local engine rotary inertia is unknown and omitted.
- Fuel occupies the main box between R02 and R24, bays 2 through 23. Closed shell midsurfaces give 8.638 m³ gross in these bays. An assumed 85% usable fraction accounts collectively for structure, equipment and ullage. Density is 800 kg/m³. Every wet bay fills at the same percentage. Each bay retains its full-volume centroid and scales its inertia with fuel mass. No free surface, slosh, transfer sequence or centre tank is modelled.
- Each retracted main gear is a 1,200 kg point including wheels, tyres and brakes. The [Airbus fleet WBM, CTL-GRD-EQP-00018768.0001001](https://studylib.net/doc/29149019/airbus-weight-balance-manual) lists 930 kg without wheels and tyres plus two wheel assemblies at 135 kg each. Treat brakes as included in the 930 kg. The assumed CG is 1,200 mm inboard of the Forward/Fork midpoint with zero X and Z offsets. The pintles remain attachment references. Local gear rotary inertia is omitted. P04 already includes gear bay covers and webs.
- Secondary structure is 1,250 kg per side for fixed edges, high-lift surfaces and supports, spoilers, ailerons, tips and miscellaneous secondary parts. This rounds half the 2,504 kg A320-100A weight-book entry in [CFK Tragflügel, Fig. 5.2.1](https://edocs.tib.eu/files/e001/323981666.pdf#page=35). No correction is applied to P04 for missing primary structure or fittings.
- Wing systems are an engineering allowance of 300 kg per side for actuation, hydraulics, fuel equipment, wiring and anti-ice ducting. Exclude fuel itself and equipment already included in gear or propulsion. Suggested sensitivity range is 200–400 kg per side.
- Systems follow P04 bay masses, centroids and scaled inertias.
- Centre box, fuselage, tail, payload and other aircraft masses remain outside this model. Fuel changes the pair mass. Fixed gross mass comparisons require a separate aircraft ledger.

## Secondary structure

The weight-book breakdown gives 865 kg leading edge and 1,639 kg trailing edge including 57 kg of tips for the pair. Separating the tips, retaining miscellaneous items in the trailing edge and scaling by 1,250/2,504 gives the following rounded masses. The CG lines are engineering assumptions for retracted surfaces.

| Group | kg per wing | Local chord from nose | Span |
|---|---:|---:|---|
| Fixed nose, slats and tracks | 432 | 10% | WA01–WA27 |
| Fixed aft edge, movable surfaces, supports and fairings | 790 | 82% | WA01–WA27 |
| Tip | 28 | 50% | WA27–geometric tip |

Each group has its own mass per unit span proportional to local chord. The [external geometry](../README.md) defines the twisted chord lines, with linear interpolation between sections. Two-point Gauss integration split at the kink retains spanwise inertia within each [P04 station](../GFEM/M01L/P04/stations.csv) interval. There is no cross-sectional spread about the lines or explicit flap-track concentration. WA intervals approximate the swept rib bays. The separate `tip` row extends from Y = 16,327 to 16,963.5 mm. Preserve its offset when transferring loads to WA27.

[Right group CGs and inertias](secondary_right.csv) summarise the ledger and are independent of fuel state.

## Reading the results

Use the ledger for individual components or the state totals for their combined properties. Right bay summaries exclude engine and gear points. Do not sum alternative representations, states, or mirrored pairs together.

Coordinates in mm use the centreline quarter chord, X forward, Y starboard, Z down. All inertia tensors are about the row's own CG in parallel aircraft axes, kg·m². Off-diagonals use the negative product convention. Mirror reflection reverses Y, Ixy and Iyz. Use the parallel-axis theorem to combine rows. All masses are kg. Lengths in the overview are plotted in metres.

## Rebuild and checks

Edit assumptions.json and run `python WB-02/mass_model/model.py` from the project root with NumPy, SciPy and Matplotlib. The script rebuilds all CSV files and the plot. It checks each cavity for paired edges and consistent orientation, computes volume moments using signed tetrahedra on triangulated quadratic faces, and verifies the P04 total and CG, state totals, positive inertias and mirrored first and second moments.
