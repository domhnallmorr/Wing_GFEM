[Phase 1](../README.md) · WB-02 · Chapter 10 of 10

# 10. Initial sizing of the lower cover

**Extending the bay 8 lower cover properties through bay 11 removed most of the high tensile stresses for a nominal mass increase of 11.83 kg per wing.** In the three resized bays, the number of skin elements above 300 MPa fell from 189 to one. All 96 stringer segments previously above that level fell below it. Bay 8 now governs both element-averaged envelopes.

[Revised GFEM](../sizing/L12E-AC06-P25.inp) · [Original GFEM](../example.inp) · [Bay results](../sizing/by_bay.csv)

## 10.1 Why the peak occurs outboard of the engine

[Chapter 9](09-results.md) identified a broad region of high tension in the lower skin and stringers. Consider the elliptical +2.5g case at maximum take-off mass, L12E-AC06-P25. From WA08 to WA09 the bending moment falls from 2,164 to 1,874 kN m, yet the median axial stress in the lower skin rises from 268 to 308 MPa between bays 8 and 9.

A simple bending couple helps explain the trend. If the upper and lower covers carry the moment through equal and opposite forces separated by a distance $h$, the force in each cover is approximately $F=M/h$. As the box gets shallower, the lever arm decreases. The cover force can therefore remain high even as the bending moment falls. The narrowing box also leaves less skin area to carry that force.

At WA09 the original model reduced three longitudinal properties together. The lower skin gauge fell from 7.5 to 6.5 mm, each lower T section fell from 385 to 300 mm² and each spar cap fell from 960 to 600 mm². Lower stringer 13 also terminates in bay 8. The nearby runouts and changing box geometry make it difficult to assign the rise to any one feature. The sizing exercise tests the combined effect of retaining the skin and stringer sections for three more bays.

## 10.2 Revised section

| Lower cover property in bays 9–11 | Original | Revised |
|---|---:|---:|
| Skin thickness | 6.5 mm | 7.5 mm |
| T section foot width | 40 mm | 40 mm |
| Clear web height | 60 mm | 70 mm |
| Foot and web thickness | 3.0 mm | 3.5 mm |
| Area per stringer | 300 mm² | 385 mm² |

The clear web height excludes the foot, so the revised area is $(40+70)\times3.5=385$ mm². The change covers 397 skin elements and 172 two-part stringer segments. The skin midsurface stays fixed. The thicker skin moves the inside face inward by 0.5 mm. The beam offsets follow that face, including 44 lower spar cap elements whose section dimensions stay unchanged.

The [element change register](../sizing/changes.csv) gives a nominal increase of 8.24 kg in skin and 3.59 kg in stringers per semi-wing, or 23.67 kg for both wings using unrounded values. The upper cover, rib and spar sections, stringer runs and fitting geometry remain as modelled in Chapter 5. We retained the inboard structure and deferred any reduction in outer-wing material until the gust envelope is available.

## 10.3 Comparing the two models

The comparison holds the L12 nodal loads, inertia and aircraft trim fixed to isolate the stiffness change. For each case we average the signed stress tensor components over each element's integration points, then calculate maximum principal stress. Each plotted location takes its highest value over the 36 cases. A stringer segment takes the higher of its foot and web results. Red identifies values strictly above 300 MPa, a screening level chosen for this exercise. It does not establish a material allowable.

![Original and revised lower skin and stringer envelopes, with the reduction in red concentrated outboard of the engine](figures/sizing_planform.png)

*Figure 10.1 – Lower cover maximum principal tension before and after sizing.*

| Full semi-wing | Original | Revised |
|---|---:|---:|
| Skin elements above 300 MPa | 201 of 3,199 | 16 of 3,199 |
| Stringer segments above 300 MPa | 118 of 1,324 | 22 of 1,324 |
| Peak skin tension | 345.8 MPa, bay 10 | 309.5 MPa, bay 8 |
| Peak stringer tension | 336.7 MPa, bay 8 | 337.2 MPa, bay 8 |

The number of highly stressed stringer segments fell sharply while the peak rose by 0.5 MPa. The original maximum was already in bay 8, just inboard of the change. A comparison of peak values alone would miss most of the improvement.

![Peak tension by rib bay, with bays 9 to 11 shaded and the 300 MPa screening level dashed](figures/sizing_comparison.png)

*Figure 10.2 – Peak element-averaged tension by bay. The new property transition is between bays 11 and 12.*

| Bay | Skin before (MPa) | Skin after (MPa) | Stringers before (MPa) | Stringers after (MPa) |
|---|---:|---:|---:|---:|
| 8 | 307.4 | 309.5 | 336.7 | 337.2 |
| 9 | 325.7 | 284.1 | 324.0 | 282.9 |
| 10 | 345.8 | 306.9 | 326.5 | 284.9 |
| 11 | 305.6 | 265.3 | 310.1 | 271.2 |
| 12 | 284.8 | 285.3 | 289.3 | 287.3 |

Bay 12 remains below the screen for both components. Of the 16 remaining skin exceedances, 15 are in bay 8 and one is element 11046 in bay 10. Of the 22 remaining stringer exceedances, 21 are in bay 8 and one is in bay 6.

## 10.4 Verification and local peaks

The original 36 direct solutions established the linear combination check in [Chapter 8](08-verification.md). For the revised stiffness matrix we solved five independent L12 cases directly. Their [linear combinations](../sizing/weights.csv) reproduce all 36 nodal load vectors within 2 × 10⁻¹⁰ in deck units. We combined the signed integration-point tensors before calculating principal stresses, so all components at a point belong to the same load case.

A sixth direct solution, L12E-AC05-P25, provided an independent check. The largest difference in a lower-cover integration-point stress component was below 0.0001 MPa. All six solutions passed the free-node, pin and root checks and all 162 station comparisons.

The [element and segment results](../sizing/comparison.csv) also retain the peak at any integration point. In bay 10 the peak skin value fell from 512.8 to 462.8 MPa. The largest remaining local values are 474.9 MPa in the bay 7 skin and 365.0 MPa in lower stringer 8 in bay 6. Review these concentrations against local geometry, load introduction and mesh resolution before drawing strength conclusions.

## 10.5 Phase 1 closeout

Retain the resized lower cover as the starting configuration for the next phase. The fixed-load study answers the initial sizing question. It leaves local peaks, stability and strength margins open. Before generating new flight loads, incorporate the additional mass and its distribution into the aircraft ledger, update the CG and inertia loads, and repeat trim. Revisit the outer wing once flexible gust response is available.

To regenerate all 36 revised CalculiX inputs, run the following command from the repository root with the [project dependencies](../../requirements.txt) installed.

~~~powershell
python Phase-01-Static/sizing/rebuild.py
~~~

The [generator](../sizing/rebuild.py) writes a new sibling directory, compares the worked deck and property register with the published copies, and checks all 36 load combinations. It generates inputs only. The original [baseline workflow](../../README.md#reproduce-the-baseline) remains available for Chapters 1–9.

---

[← Chapter 9](09-results.md) · [Contents](../README.md) · [Decision log](../decisions.md)
