[Phase 1](../README.md) · WB-02 / v0.1 · Chapter 1 of 10

# 1. Initial static assessment

Where should we look first when sizing the wing? The largest bending moment occurs at the root, but the highest median cover stresses occur eight bays farther out. This study follows the loads from the complete aircraft to the individual members of a swept wing box to explain that difference.

![Right wing shell model with the upper covers removed](figures/wing.png)

*Figure 1.1 — Right wing box, viewed from above. The orange extension houses the landing gear support structure. The red panel is part of the engine load path.*

## 1.1 Scope

WB-02 is a generic, A320-class twin-engine transport. The class gives us a practical scale for the span, masses and propulsion loads. The project combines reference dimensions with assumed structure, mass distributions and aerodynamic coefficients. It cannot establish the capabilities of a particular aircraft.

We examine symmetric, quasi-static manoeuvres with retracted gear. First we balance the whole aircraft in vertical force, longitudinal force and pitch. We then isolate the exposed right wing and transfer its loads to a fixed-root global finite element model (GFEM). CalculiX solves the elastic response. Section equilibrium and direct comparisons with simpler calculations help identify modelling mistakes.

The first release freezes the **unsized** structure. It answers three questions.

1. Can the assumed mass, lift, thrust and drag distributions be put into equilibrium?
2. Does the FE model receive the intended forces and moments and transmit them to the root?
3. Which cases and regions deserve closer examination before we change the structure?

No allowable stresses, buckling limits, ultimate factors or reserve factors have been applied. Gusts, rolling, landing impact, fatigue, control authority and aeroelastic redistribution lie outside this assessment.

## 1.2 Follow one case

The worked example is **L12E-AC06-P25**. L12 identifies the powered load set, E the elliptical distribution, AC06 the full-fuel 77 t aircraft and P25 the +2.5g condition. The following records let a reader audit the same case at successive points.

| Stage | Quantity to find | Record |
|---|---|---|
| Aircraft | 77,000 kg and CG at 24.37% MAC | [Mass and CG](../WB-02/aircraft/AM-02/cg.csv) |
| Trim | 1,945.72 kN total wing lift | [Whole-aircraft balance](../WB-02/external_loads/runs/L12/balance.csv) |
| Isolation | 511.99 kN net upward shear at WA01 | [Right-wing loads](../WB-02/external_loads/runs/L12/root.csv) |
| Transfer | 108.4 kN forward at node 31624 | [Complete solver input](../example.inp) |
| Recovery | 1,662.02 mm upward at WA27 | [Station motion](../results/motion.csv) |
| Interpretation | 308.12 MPa median lower-skin tension in bay 9 | [Bay statistics](../results/bays.csv) |

## 1.3 Reading the evidence

The aircraft definition sets the load level. The structural definition sets the stiffness. Keeping them separate lets us see how either affects the response. A change to a skin gauge affects both and ultimately requires a new mass ledger and load calculation.

Python generates load tables and solver decks. NumPy and SciPy support the force distribution, response recovery and linearity check. Matplotlib produces the plots. The [reproduction guide](../../README.md) identifies the starting records and the checks that can be repeated without a solver. The [decision log](../decisions.md) records assumptions that should be reconsidered as the model develops.

---

[Contents](../README.md) · [Chapter 2 →](02-aircraft.md)
