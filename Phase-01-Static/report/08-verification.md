[Phase 1](../README.md) · WB-02 / v0.1 · Chapter 8 of 9

# 8. Verification and limitations

## 8.1 What the checks establish

A balanced root reaction alone cannot show whether the loads arrived in the intended bay. A force can be misplaced and compensated by a couple, leaving the same root result. We therefore compare the source loads, mapped forces and solver recovery along the span as well as at the boundary.

| Check | Largest observed magnitude | Acceptance criterion |
|---|---:|---:|
| Aircraft longitudinal force residual | 0 N | Numerical closure |
| Aircraft vertical force residual | $9.32\times10^{-10}$ N | Numerical closure |
| Aircraft pitch residual | $5.48\times10^{-9}$ N m | Numerical closure |
| Free parent node residual norm | 1.583 N | < 5 N |
| Pin force component error | 0.4901 N | < 1 N |
| Root force component residual | 1.421 N | < 3 N |
| Root moment component residual | 1.452 N m | < 15 N m |

Values are rounded upwards where appropriate. The [load checker](../WB-02/external_loads/tests/check_l12.py) verifies the generated load pack. The [solver checks](../results/checks.csv) use the six physical pin directions in the actual deck. At free parent nodes we subtract applied forces from the grouped solver forces and exclude pins, reference points and restrained nodes. The clamp balance includes the reaction moment about WA01.

## 8.2 Why there are two cut counts

Each source case contains 27 WA planes and a pair of cuts immediately before and after each of the gear and engine point loads. That gives $36\times31=1,116$ source resultants. The solver comparison uses only the 27 WA planes, giving **972 comparisons**.

For the applied-load check we replace the ERP by the independent analytical pin loads. WA07 includes Front7 and WA08 is 30 mm outboard of Front8. All four pins therefore enter or leave the free body together at the WA cuts. A cut through the fitting group would require its individual pin forces.

CalculiX expands shells and beams internally. The [section recovery script](../WB-02/GFEM/src/l12_sections.py) assigns each expanded node to its parent for cut membership, uses its expanded coordinates for moments and excludes the restraint. This is an equilibrium check based on nodal forces. It does not integrate stresses over a cut face.

![Maximum component residual as a fraction of the allowed error at each station](figures/checks.png)

*Figure 8.1 — Worst residual across all cases at each station. The dashed line marks the acceptance threshold.*

Force and moment use separate scales. For each case the largest absolute applied global force component over all WA planes sets the force scale. The moment scale is defined analogously. Each residual component must be below 0.01% of its case scale. This avoids dividing by a near-zero local component. The largest absolute errors across the study are 12.21 N and 68.64 N m. All station checks passed.

| AC06 elliptical +2.5g at WA01 | Source | Mapped with pins | Solver recovery |
|---|---:|---:|---:|
| Upward force (kN) | 511.986 | 511.986 | 511.991 |
| Bending (kN m) | 4,100.980 | 4,100.980 | 4,101.026 |
| Torsion (kN m) | 176.483 | 176.483 | 176.453 |
| Edgewise moment (kN m) | −150.627 | −150.627 | −150.583 |

The last column comes from the sum of outboard forces. The separate root check uses restraint forces. Rounding in the exported fields accumulates differently in these two calculations. [All station comparisons](../results/sections.csv) retain the signed component errors.

## 8.3 Linearity and fitting sensitivity

The 36 nodal load vectors span five independent directions at the numerical rank used here. Pivoted QR selects five directly solved cases. A least-squares fit to the load vectors supplies weights for reconstructing the other responses. We compare translations, rotations, stress tensor components and reactions before taking extrema or calculating von Mises stress.

The [linearity table](../results/linearity.csv) gives maximum differences of 0.0000993 mm, 0.000482 mrad, 0.0000683 MPa and 0.530 N. The envelopes use the 36 direct solutions. The five-vector basis depends on this particular load family and unchanged linear stiffness.

A separate [zero-thrust P25 sensitivity](../05_Analysis/static/P04-fittings/sensitivity.csv) varied the added plate and web thicknesses together.

| Thickness multiplier | WA27 upward (mm) | ERP global Z motion (mm) |
|---:|---:|---:|
| 0.5 | 1,701.33 | −25.47 |
| 1.0 | 1,700.45 | −32.95 |
| 2.0 | 1,699.28 | −35.18 |

The last station moves by about 2 mm across the range while local ERP motion changes by nearly 10 mm. Agreement in global bending alone gives little evidence about fitting stiffness.

## 8.4 Open verification issues

- **Mass under gravity.** The original full gravity check gave −15,862.94 N at the clamp against −15,906.83 N from element volumes, a difference equivalent to 4.476 kg. Excluding gravity on the 226 root-touching elements while retaining their stiffness gave 1,595.95071 kg from reactions against 1,595.95068 kg from volumes. This localises the discrepancy to loading near the restraint. Its cause remains unresolved. M01 retains the volume mass. L12 applies inertia externally and passes its own reaction checks.
- **Displacement scale.** The worked case moves WA27 through 11.5% of the projected structural span. A geometrically nonlinear comparison would help establish the accuracy of the small-displacement result.
- **Model fidelity.** The fixed root, assumed drag split, prescribed thrust and generic attachment stiffness affect the response. No comparison with test data, measured strains or an aircraft loads database has been made.
- **Stress recovery.** Nodal equilibrium cannot establish convergence of a local peak. Runouts, pin holes, shell bending and panel stability need separate treatment before sizing decisions.

---

[← Chapter 7](07-transfer.md) · [Contents](../README.md) · [Chapter 9 →](09-results.md)
