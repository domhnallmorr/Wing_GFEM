# L12 | Maximum continuous thrust and balanced drag

36 powered cases, matching L11's six AC01–AC06 mass states, +1g/+2.5g/−1g and elliptical/Schrenk lift laws. L11 remains unchanged as the zero-thrust reference. Run `python WB-02/external_loads/src/l12.py` after L11, then `python WB-02/external_loads/tests/check_l12.py`.

## Assumptions

- 108.4 kN forward per engine in every case, from CFM56-5B4 reference-condition maximum continuous thrust (EASA TCDS E.003 Issue 06, section III.6.2). This is a prescribed structural sensitivity at 150 m/s TAS, not an installed engine performance prediction.
- AG-01 thrust axis coincides with the existing M01 engine/pylon CG: no added free moment at the ERP. Fz remains the signed manoeuvre inertia. Engine torque and gyroscopic moments remain zero. Both thrust and inertia are in the single `engine_pylon` row for pylon transfer.
- Total drag equals total thrust, 216.8 kN. Provisionally allocate 50% to the entire wing (including centre strip), 50% to remaining airframe at the AG-01 fuselage axis Z = −1 m. The wing allocation is configurable in `config/L12.toml`. The remaining drag is a single equivalent force; no separate tail/nacelle drag estimate. This allocation is assumed, not sourced from aerodynamic data.
- Distribute wing drag aft parallel to −X in proportion to projected strip area, irrespective of lift sign. Use the strip area centroid on the ruled quarter chord. Translate drag to the existing lift reference by an equivalent free couple so both force and first moments are preserved; retain original L07 pitching couples. `drag.csv` gives the original drag lines of action (right half, plus half the non-wing drag at the centreline).
- Recompute vertical/longitudinal force and pitch balance with the actual AM-02 CG, unchanged signed inertia and tail arm. With nose-up positive, use `Lw + Lt = nW` and `(xw-xcg)Lw + (xt-xcg)Lt + M0 + Mthrust + Mdrag = 0`. Symmetry cancels aircraft roll/yaw. No flight feasibility, climb/descent, speed/envelope, control authority or actual drag polar is inferred.

## Outputs

- `cases/`: 36 complete exposed right-wing source load cases, N and mm; moments N mm. Apply one case at a time. Centre strip, non-wing drag, tail and fuselage loads are not directly applied to the exposed wing. Do not duplicate inertia or thrust.
- `applied.csv`: right-half ledger in SI, including centre strip and a half share of non-wing drag at Y=0 for aircraft equilibrium. Tail force and aircraft CG/weight are in `balance.csv` and AM-02. Do not apply this ledger directly to the wing. Mirror the half ledger for the whole-aircraft balance; count total weight only once.
- `cuts.csv`: all six signed global outboard resultants about the reported station, N and N m. `stations.csv`, `root.csv` and `envelope.csv` retain L11 vertical bending/torsion conventions. Forward force is along local forward, axial force along local outboard span, and edgewise moment about local down (right-handed). Independent extrema are not combined load cases.
- `balance.csv`: total aircraft thrust and positive drag magnitudes, signed pitch contributions, trimmed lift and residuals. `drag.csv`: individual right-half drag loads, in SI. `cases.json`: input hashes and assumptions. `L12_loads.zip`: complete pack.

These are generic structural screening cases only; do not treat them as certified or achievable flight loads.
