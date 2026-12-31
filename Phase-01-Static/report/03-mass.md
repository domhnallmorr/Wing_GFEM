[Phase 1](../README.md) · WB-02 / v0.1 · Chapter 3 of 9

# 3. Aircraft mass model

## 3.1 Two free bodies, one mass budget

The complete aircraft needs a gross mass and centre of gravity for trim. The exposed wing needs the positions of individual masses for bending and torsion. We assemble the wing first, mirror it and include the pair once in the aircraft budget.

![Operating empty aircraft mass groups with longitudinal locations](figures/mass_side.png)

*Figure 3.1 — Operating empty mass distribution. The wing group includes both propulsion assemblies and the retracted main gear.*

| Right side, dry | Mass (kg) | Representation |
|---|---:|---|
| P04 primary box | 1,622.045 | Element volumes and centroids aggregated by bay |
| Engine and pylon | 3,000 | Combined point at the engine reference point (ERP) |
| Retracted main gear | 1,200 | Point 1.2 m inboard of the assumed pintle midpoint |
| Secondary structure | 1,250 | Distributed leading edge, trailing edge and tip |
| Systems | 300 | Distributed equipment and services |
| **Dry right wing** | **7,372.045** | **M01** |

The [M01 ledger](../WB-02/mass_model/frozen/M01/mass_model/ledger.csv) provides positions as well as masses. The two dry wings total 14,744.091 kg. The [15 remaining groups](../WB-02/aircraft/frozen/AM-01/components.csv) contribute 27,255.909 kg, including 9,300 kg of fuselage, 1,400 kg of centre box and 1,135 kg of tail structure. The operating-items allocation closes the 42,000 kg target. This is a mass budget with assumed group locations.

## 3.2 Loading the aircraft

Fuel occupies bays 2–23 between ribs 2 and 24. A gross volume of approximately 8.638 m³ per side, 85% usable volume and 800 kg/m³ density give about 5,874 kg per side. All wet bays retain their full-volume centroid and use the same fill fraction. The [tank table](../WB-02/mass_model/frozen/M01/mass_model/tank_bays.csv) allows a different sequence to be explored later. Centre fuel affects trim but lies outside the exposed wing.

Cabin groups carry 25%, 30% and 25% of the payload at stations 8, 16 and 24 m. The two holds each carry 10% at stations 9 and 24.5 m. Their weighted mean is STA 16.150 m. The centre tank is at STA 15.5 m. These [loading rules](../WB-02/aircraft/AM-02/groups.csv) impose symmetry and omit seat and hold capacity constraints.

| State | Description | Payload (kg) | Wing pair fuel (kg) | Centre fuel (kg) | Gross (kg) | CG (% MAC) |
|---|---|---:|---:|---:|---:|---:|
| AC01 | Light | 0 | 3,000 | 0 | 45,000 | 25.37 |
| AC02 | Zero-fuel boundary | 20,500 | 0 | 0 | 62,500 | 23.37 |
| AC03 | Nominal | 15,000 | 8,000 | 0 | 65,000 | 25.51 |
| AC04 | Landing mass, gear retracted | 20,500 | 3,500 | 0 | 66,000 | 24.22 |
| AC05 | Maximum payload at take-off mass | 20,500 | 11,748 | 2,752 | 77,000 | 25.20 |
| AC06 | Full fuel at take-off mass | 16,252 | 11,748 | 7,000 | 77,000 | 24.37 |

AC02 deliberately removes wing fuel relief. AC04 is a mass point for a flight manoeuvre. No ground reaction is applied. AC05 and AC06 carry identical wing fuel and gross mass, so their comparison isolates the influence of the changed aircraft mass distribution on trim.

## 3.3 Worked example — AC06

From the [first moments](../WB-02/aircraft/AM-02/moments.csv), the empty aircraft contributes −111,393.64 kg m in X. Payload contributes $16,252(13.630-16.150)=-40,955.04$ kg m. Centre fuel contributes −13,090.00 kg m and wing fuel −38,780.25 kg m.

$$
x_{CG}=\frac{\sum m_i x_i}{\sum m_i}
=\frac{-204218.93}{77000}=-2.65219\ \mathrm{m}
$$

The [loaded CG](../WB-02/aircraft/AM-02/cg.csv) therefore lies at STA 16.28219 m and $100(-1.59861-x_{CG})/4.32327=24.37\%$ MAC. The same calculation gives $z_{CG}=-0.77002$ m. We need both coordinates because thrust introduces pitch through a vertical arm.

The full right side carries 13,246.045 kg. At +2.5g it contributes about 324.75 kN downward, including 73.55 kN at the ERP. Moving that mass to the root would leave its force unchanged while removing most of its bending relief. This is why the mass ledger retains the centroids.

---

[← Chapter 2](02-aircraft.md) · [Contents](../README.md) · [Chapter 4 →](04-structure.md)
