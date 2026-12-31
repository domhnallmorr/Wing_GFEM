# L11 | Preliminary right-wing manoeuvre loads

Generic WB-02 study at 150 m/s TAS, density 1.225 kg/m³. E is elliptical and S is Schrenk. P25 is +2.5g, N10 is −1g and P10 reproduces L09 at +1g. Each uses one of AC01–AC06 in order of light, zero fuel, nominal, max landing mass, max takeoff mass with maximum payload, max takeoff mass with full fuel. AC02 is a structural boundary. All use retracted gear.

Use one complete cases/ CSV per load case. These are source loads on the exposed right wing, before nodal transfer. Coordinates are mm in WB-02 axes (+X forward from root quarter chord, +Y right, +Z down). Forces are N and free couples are N mm at each listed point. Transfer force and moment once. Inertia relief is included. Do not add gravity, tail, fuselage or centre-strip loads. Preserve the same-case WA01 resultants when mapping to the structure.

The combined applied.csv is an SI audit ledger with the centre strip for whole-aircraft balance only. cuts.csv gives global outboard sums in N and N m, not support reactions. stations.csv and root.csv use kN and kN m, upward shear, upward bending and nose-up torsion positive. Envelope components are independent extrema. Use the identified original cases for combined loads.

Quasi-static vertical and pitch equilibrium, no pitch acceleration. The full-wing free pitching couple stays fixed at the L07 value while wing lift and tail force are rebalanced at each factor. M01 mass loads scale with signed n. These prescribed benchmarks omit thrust, drag, aerodynamic limits, elevator authority, rate effects and flexibility. No flight, certification or sizing use.
