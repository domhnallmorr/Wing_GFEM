# Engineering decision log

[Phase 1 contents](README.md) · [Reproduction guide](../README.md)

These entries trace the modelling decisions that affect interpretation of v0.1. The revision identifiers refer to engineering baselines.

| Revision | Decision and reason | Consequence for the next assessment |
|---|---|---|
| AG-01 | Move the wing 0.370 m forward relative to the body and retain absolute nose stations. This provides a common datum for trim. | Recompute tail and thrust arms whenever the loaded CG moves. |
| AC-01 / AM-02 | Compare six mass distributions, including two at 77 t and a zero-fuel boundary. | Gross mass alone cannot identify the critical case. Retain the individual CGs. |
| B01 | Adopt the rib 6 alignment that continues toward the support structure. Available schematics leave the connection uncertain. | Revisit the inboard gear load path before ground loads. |
| I02 | Vary stringer runs with taper, recording inferred runouts separately from assumed endpoints. | Check local load transfer and the S10 overlap at the front cap. |
| M01L | Align front-web spacing with the two cap edges in the final bay. | Keep node IDs and station operators together when remeshing. |
| P04 | Use upper I and lower T sections with equal net areas within each family. | Compare axial demand and stability independently. Equal area does not imply equal stability. |
| M01 | Use element-volume mass after the root gravity discrepancy was isolated. Add secondary structure, systems, fuel and installations separately. | Reconcile plate mass and the clamped-region gravity discrepancy when updating the model. |
| L07–L09 | Compare two lift laws and include the free pitching couple and tail balance. | The outboard cover envelope depends on lift shape. |
| L11 | Retain a zero-thrust reference with signed inertia and a fresh trim solution at each load factor. | Provides a controlled comparison with the powered cases. |
| P04 fittings | Replace broad attachment patches with physical triangular plates and place the rear pin at half local box chord. | Pin loads depend on geometry. Local fitting stresses also depend on plate stiffness. |
| L12 | Apply 108.4 kN per engine through the ERP and balance with drag. Split drag equally between wing and remaining aircraft as a provisional assumption. | Test other thrust settings and drag allocations before extending the envelope. |
| v0.1 | Keep a fixed root and solve all 36 cases directly. Compare against linear combinations of five independent cases. | Recheck geometric nonlinearity and centre-box compliance before interpreting large movements as flight deflections. |
| Phase 1 closeout | Extend the lower cover gauge and T section through bay 11 at fixed L12 loads. | [Chapter 10](report/10-sizing.md) records the local peaks and mass increment to carry into the next trim calculation. |

## Baseline to preserve

The [results](report/09-results.md) identify demand in the initial structure. Record any later sizing changes by bay, section and rationale. Keep the original load case identifiers when comparing like-for-like results and issue a new load revision when the underlying mass or aerodynamic assumptions change.
