[Phase 1](../README.md) · WB-02 / v0.1 · Chapter 7 of 10

# 7. Applying the loads to the GFEM

## 7.1 From a free body to a solver input

The [worked load file](../WB-02/external_loads/runs/L12/cases/L12E-AC06-P25.csv) contains X, Y, Z in mm, forces in N and free couples in N mm. The aircraft audit ledger uses metres and includes centre-strip and body terms. Using that ledger directly in the solver would change both the free body and the units.

The first exposed strip illustrates the distinction between force and moment. At approximately $(-866.48,2217.68,-194.02)$ mm it applies 3.600 kN aft, 50.672 kN up and a free pitch couple of −32.418 kN m, with a small yaw couple. Placing only the force on a convenient spar node loses the free couple and changes the moment arm.

## 7.2 Distributing a source

The [mapping routine](../WB-02/GFEM/src/l12_batch.py) finds spar and gear-web nodes inside the strip interval. The main gear uses the bounding WA stations. If fewer than eight eligible nodes are available or their X extent is below 400 mm, the search expands to all parent nodes inside that interval. Tip sources use WA27. The root is excluded.

For a source at $\mathbf p$, let $\mathbf q_i=\mathbf x_i-\mathbf p$, $\mathbf c$ be the mean of the offsets and $\mathbf d_i=\mathbf q_i-\mathbf c$. For $N$ receiving nodes define

$$
\mathbf J=\sum_i[(\mathbf d_i\cdot\mathbf d_i)\mathbf I-\mathbf d_i\mathbf d_i^T],
\qquad \mathbf J\boldsymbol\omega=\mathbf M-\mathbf c\times\mathbf F.
$$

The [distribution function](../WB-02/GFEM/src/l11_p04.py) assigns

$$
\mathbf f_i=\frac{\mathbf F}{N}+\boldsymbol\omega\times\mathbf d_i.
$$

The first term shares translation equally. The second sums to zero force because the centred offsets sum to zero. Its moment replaces the difference between the requested couple and the moment already supplied by the equal forces. The code checks the conditioning of $\mathbf J$ and the six residuals for every source before accumulating nodal loads.

This construction preserves global resultants. It does not predict actual chordwise pressure or the detailed load pattern at gear pintles. No extra gravity step is added because the source forces already include inertia.

## 7.3 Engine load path

The engine row bypasses the distribution above. Node 31624 receives translation loads and node 31625 represents rotations. The powered example applies $(108400,0,73549.875)$ N and zero free couple. Offsets to the physical pins generate moments without adding a second thrust couple at the ERP.

![Forward pylon brackets and spigot on the wing mesh](figures/forward.png)

*Figure 7.1 — Forward triangular fittings and spigot.*

![Aft lug attached beneath the lower skin](figures/rear.png)

*Figure 7.2 — Rear lug at the assumed mid-box position.*

| Pin | Node | X / Y / Z (mm) | Active directions |
|---|---:|---|---|
| Front7 | 31541 | −1768.406 / 5626.0 / −255.129 | Z |
| Front8 | 31542 | −1916.933 / 5935.0 / −292.558 | Z |
| Spigot | 31543 | −2107.669 / 5780.5 / −169.257 | X, Y |
| Rear lug | 31544 | −2963.108 / 5805.1 / −163.986 | Y, Z |

These coordinates come from the powered deck. The I02 interface table contains earlier construction references. The forward pins project 125 mm forward. The spigot drops 100 mm from its reference. The rear pin lies 125 mm below the interpolated lower skin at 50% of local box chord. The original 82% position was 629 mm farther aft. This moves the load path and changes the reaction arms.

For each active direction $\mathbf a_j$, form one column containing $\mathbf a_j$ and $(\mathbf r_j-\mathbf r_{ERP})\times\mathbf a_j$. Solving the resulting six equilibrium equations gives six scalar pin forces. With this idealisation the individual reactions follow from equilibrium. The elastic plates determine how those reactions spread into the surrounding shell structure.

### Worked check — loads on the wing

| Component (kN) | L12E-AC06-P25 | L12E-AC06-N10 |
|---|---:|---:|
| Front7 Z | +30.097 | −75.077 |
| Front8 Z | +27.567 | −97.941 |
| Rear lug Z | +15.886 | +143.598 |
| **Sum Z** | **+73.550** | **−29.420** |
| Spigot X | +108.400 | +108.400 |

The −1g vertical resultant is smaller in magnitude, yet the forward and rear reactions oppose each other much more strongly. Thrust still acts forward below the pins when vertical inertia reverses. The reaction couple required to balance pitch therefore changes substantially. This is why selecting a fitting case from the largest absolute engine inertia alone would miss the critical reactions. See [all pin forces](../results/pins.csv).

## 7.4 Local section axes

Let $\mathbf s$ point outboard along the station axis and $\mathbf f$ be the normalised cross product of $\mathbf s$ with global down. Local down is $\mathbf f\times\mathbf s$. The reported upward shear is $-F_Z$, upward bending is $-\mathbf f\cdot\mathbf M$, torsion is $\mathbf s\cdot\mathbf M$ and edgewise moment is $(\mathbf f\times\mathbf s)\cdot\mathbf M$. This distinguishes vertical shear from local transverse shear on a swept, inclined wing.

The worked case has 64.893 kN net global forward force on the exposed wing and 60.741 kN along local forward at WA01. The difference comes from projection. The whole aircraft remains in longitudinal equilibrium.

---

[← Chapter 6](06-loads.md) · [Contents](../README.md) · [Chapter 8 →](08-verification.md)
