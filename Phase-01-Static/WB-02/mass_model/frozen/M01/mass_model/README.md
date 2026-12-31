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
- Systems follow the installation assumptions below and remain fixed across fuel states.
- Centre box, fuselage, tail, payload and other aircraft masses remain outside this model. Fuel changes the pair mass. Fixed gross mass comparisons require a separate aircraft ledger.

## Secondary structure

[S01](frozen/S01/distribution.csv) freezes all 53 right-side entries. Each rebuild checks bay IDs, masses, CGs and tensors against S01 before writing outputs. The archived script and settings record the pre-systems configuration and use paths relative to the original mass_model directory.

The weight-book breakdown gives 865 kg leading edge and 1,639 kg trailing edge including 57 kg of tips for the pair. Separating the tips, retaining miscellaneous items in the trailing edge and scaling by 1,250/2,504 gives the following rounded masses. The CG lines are engineering assumptions for retracted surfaces.

| Group | kg per wing | Local chord from nose | Span |
|---|---:|---:|---|
| Fixed nose, slats and tracks | 432 | 10% | WA01–WA27 |
| Fixed aft edge, movable surfaces, supports and fairings | 790 | 82% | WA01–WA27 |
| Tip | 28 | 50% | WA27–geometric tip |

Each group has its own mass per unit span proportional to local chord. The [external geometry](../README.md) defines the twisted chord lines, with linear interpolation between sections. Two-point Gauss integration split at the kink retains spanwise inertia within each [P04 station](../GFEM/M01L/P04/stations.csv) interval. There is no cross-sectional spread about the lines or explicit flap-track concentration. WA intervals approximate the swept rib bays. The separate `tip` row extends from Y = 16,327 to 16,963.5 mm. Preserve its offset when transferring loads to WA27.

[Right group CGs and inertias](secondary_right.csv) summarise the ledger and are independent of fuel state.

## Systems

[SYS01](frozen/SYS01/distribution.csv) freezes 121 right-side entries and the [route assumptions](frozen/SYS01/assumptions.json). The rebuild checks both before replacing results. SYS01 and secondary revision S01 are component revisions, independent of static load case IDs.

[Group properties](systems_right.csv) · [Distribution plot](systems.png)

Each systems row in assumptions.json gives kg per side, route, first and last bay inclusive, and X offset in mm (positive forward). Mass is uniform per metre of projected span within each run. Overlapping runs add. Each bay uses the P04 web mass centroid and scaled inertia for front or rear runs, or the wet cavity centroid and scaled volume inertia for tank equipment. These are installation proxies, including in Z. The systems are dry mass even when fuel is absent.

| Group | Allocation and assumed location |
|---|---|
| Flight controls | 30 kg slat drives 80 mm ahead of front web in bays 2–23. 60 kg flap and spoiler drives 150 mm aft of rear web in 3–19. 30 kg outboard actuators 100 mm aft in 20–25. Excludes passive tracks and supports in S01. |
| Hydraulics | 35 kg lines in bays 1–25 plus 15 kg inboard service equipment in 1–7, all 50 mm aft of rear web. Excludes actuators. |
| Fuel equipment | 36 kg pumps and valves in bays 2–4 plus 24 kg lines and gauging in 2–23. |
| Electrical | 15 kg per web across bays 1–26 for harnesses and instrumentation. |
| Anti-ice | 10 kg feed in bays 1–7 and 30 kg distribution in 8–24, 100 mm ahead of front web. |

These are generic allowances and equivalent routes. The model does not resolve actual brackets, individual LRUs or equipment rotary inertia. Group CGs summarise the ledger and are not extra point masses.

## Reading the results

Use the ledger for individual components or the state totals for their combined properties. Right bay summaries exclude engine and gear points. Do not sum alternative representations, states, or mirrored pairs together.

Coordinates in mm use the centreline quarter chord, X forward, Y starboard, Z down. All inertia tensors are about the row's own CG in parallel aircraft axes, kg·m². Off-diagonals use the negative product convention. Mirror reflection reverses Y, Ixy and Iyz. Use the parallel-axis theorem to combine rows. All masses are kg. Lengths in the overview are plotted in metres.

## Rebuild and checks

After rebuilding, run `python WB-02/mass_model/check_mass.py` from the project root. This independently checks the exported mass, first moments, origin inertias, mirroring, fuel scaling and bay reconciliation. For the right wing at 1g downward (9.80665 m/s²), the applied weight alone gives the following reference resultants about I02 WA01. These are external moments in aircraft axes, before reactions or lift.

| State | Fz kN | Mx kN m | My kN m |
|---|---:|---:|---:|
| dry | 72.2951 | 295.2107 | 77.9794 |
| low | 78.0555 | 322.4153 | 88.7166 |
| mid | 101.0972 | 431.2336 | 131.6654 |
| high | 129.8993 | 567.2565 | 185.3513 |

Use the component ledger once per side and state. Preserve each CG and its offset moment. Four swept web CGs in bays 13 and 14 fall outside the corresponding constant-Y WA intervals by up to 13.6 mm. Use actual coordinates for constant-Y cuts and retain physical bay IDs for attachment mapping. Preserve the tip overhang and transfer gear and engine loads through their interfaces. Avoid duplicating structural gravity. This check covers the mass ledger only and does not resolve the [P04 clamp reaction discrepancy](../GFEM/M01L/P04/mass/README.md).

Edit assumptions.json and run `python WB-02/mass_model/model.py` from the project root with NumPy, SciPy and Matplotlib. The script rebuilds all CSV files and the plot. It checks each cavity for paired edges and consistent orientation, computes volume moments using signed tetrahedra on triangulated quadratic faces, and verifies the P04 total and CG, state totals, positive inertias and mirrored first and second moments.
