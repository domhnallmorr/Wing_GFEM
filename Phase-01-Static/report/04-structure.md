[Phase 1](../README.md) · WB-02 / v0.1 · Chapter 4 of 9

# 4. Wing structural definition

## 4.1 Load paths

The box extends between front and rear spars. In positive bending the upper cover and its longitudinal stiffeners carry compression and the lower cover carries tension. The spar webs transmit vertical shear. The covers and webs together form a closed path for torsional shear flow. Ribs maintain the section shape and distribute local loads into this system.

![Exposed ribs, front and rear webs, gear extension and aft fitting web](figures/wing.png)

*Figure 4.1 — Shell structure with upper covers removed. Beam profiles are omitted from this view.*

The root rib has front and rear X coordinates of −87.05 and −2,787.05 mm, giving a 2.700 m box chord. The [inboard line definition](../WB-02/GFEM/frozen/B01/B_lines.csv) follows alignment B around the gear extension. The position of the rib 6 continuation is a working interpretation. The false spar, gear webs and covers contribute stiffness. The separate diagonal and gear edge beam shown in the construction geometry are excluded from P04.

A bay is named after its inboard rib. Bay 9 runs from rib 9 to rib 10. A constant-Y section through swept webs can cross more than one physical bay. We keep the connectivity-based bay for stress reporting and use actual coordinates to sum loads across a cut.

## 4.2 Cover reinforcement

![Upper and lower stringer runs with rib numbers and basis for each runout](figures/schedule.png)

*Figure 4.2 — I02 stringer schedule. A fractional endpoint locates a runout within a bay.*

Stringer numbers increase aft. There are 16 upper paths and 17 lower paths. Lower S9 and S10 each have two parts, which explains the difference between the number of paths and the 15 lower identifiers. The [run register](../WB-02/GFEM/frozen/I02/runs.csv) records where a position was inferred or estimated. Inspection zones help locate terminations but cannot establish the exact production geometry.

Upper S10 runs into the front spar at rib 18. The clearance check flags seven overlaps with the front upper cap. The model retains both complete areas. Local trimming and load transfer into the cap remain unresolved. Stress at that termination requires separate interpretation.

## 4.3 Initial property schedule

All dimensions below are in millimetres. These are starting values for stiffness studies. The [gauge table](../WB-02/GFEM/M01L/reference/P01/gauges_mm.csv) and [beam register](../WB-02/GFEM/M01L/P04/members.csv) define what was actually modelled.

| Bays | Upper | Lower | Front web | Rear web | Rib schedule | Profile family |
|---|---:|---:|---:|---:|---:|---:|
| 1–4 | 9.0 | 8.0 | 6.0 | 6.0 | 3.0 | 1 |
| 5–8 | 8.5 | 7.5 | 6.5 | 7.0 | 4.0 | 1 |
| 9–13 | 7.5 | 6.5 | 5.0 | 5.0 | 3.0 | 2 |
| 14–19 | 6.5 | 5.5 | 4.0 | 4.0 | 2.5 | 2 |
| 20–26 | 5.5 | 4.5 | 3.0 | 3.0 | 2.0 | 3 |

![I and T section families drawn against representative skin thicknesses](figures/sections.png)

*Figure 4.3 — P04 section families, with upper and lower profiles paired by net area.*

| Family | Cap width × depth | Upper I foot / clear web / flange | Lower T foot / clear web | Wall | Area per stringer (mm²) |
|---|---|---|---|---:|---:|
| 1 | 80 × 12 | 40 / 40 / 30 | 40 / 70 | 3.5 | 385 |
| 2 | 60 × 10 | 35 / 40 / 25 | 40 / 60 | 3.0 | 300 |
| 3 | 40 × 8 | 30 / 35 / 25 | 40 / 50 | 2.5 | 225 |

For family 1 the upper area is $3.5(40+40+30)=385$ mm². The lower area is $3.5(40+70)=385$ mm². Equal area preserves axial rigidity for a common material. The different centroid positions and second moments change bending stiffness and stability. The [section file](../WB-02/GFEM/M01L/P04/sections_mm.csv) gives full flange widths and clear web heights.

At WA09 the lower gauge falls by 13.3%, the individual stringer area falls by 22.1% and each cap area falls from 960 to 600 mm². Several stiffness changes therefore coincide. The next gauge break, at WA14, retains family 2. These two locations provide useful comparisons in [Chapter 9](09-results.md).

## 4.4 Properties applied to the mesh

![Bay-by-bay shell thicknesses, stringer sections and spar cap properties](figures/initial_properties.png)

*Figure 4.4 — Initial properties by bay. The vertical markers identify the start of each new property zone.*

The shell and beam section cards in the [powered example deck](../example.inp) supply the plotted dimensions. Each stringer area is the sum of its rectangular beam parts on a single segment. The skin is excluded. The [bay table](../results/initial_properties.csv) gives the values used for comparison with the [stress results](09-results.md).

![Thickness of the upper and lower cover shells including the gear extension](figures/initial_covers.png)

*Figure 4.5 — Cover thickness on the right wing. Both plots use the same colours for equal gauges.*

The upper cover is 1 mm thicker than the lower cover throughout the main box. The gear extension retains 8.5 mm above and 7.5 mm below. Its shell assignments follow the component boundary, so applying the main box schedule by span coordinate alone would give the wrong gauge in part of the extension.

![Upper I and lower T stringer area and runouts](figures/initial_stringers.png)

*Figure 4.6 — Individual stringer areas and runouts. Each trace follows the beam reference path.*

The number of active stringers varies within each section family. For example, the interrupted lower runs leave a gap inboard even though the area of each remaining stringer is still 385 mm². A comparison of total stiffening area at a cut must account for both the number of intersected members and the area of each one.

![Spar web shell thickness and main rib thickness](figures/initial_webs.png)

*Figure 4.7 — Front and rear spar web gauges and main rib gauges.*

The rear spar web is 0.5 mm thicker than the front web in bays 5–8. The two gauges coincide elsewhere. At WA14 both webs reduce from 5 to 4 mm while the caps remain 60 × 10 mm. This provides a useful comparison with WA09, where the caps and webs change together.

Run [properties.py](../properties.py) to regenerate Figures 4.4–4.7 and the bay table from the released deck and member register.

---

[← Chapter 3](03-mass.md) · [Contents](../README.md) · [Chapter 5 →](05-model.md)
