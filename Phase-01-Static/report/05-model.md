[Phase 1](../README.md) · WB-02 / v0.1 · Chapter 5 of 10

# 5. Finite element model

## 5.1 From geometry to stiffness

The released [example deck](../example.inp) contains the complete right-wing structure, engine constraints and one static step. The system uses N, mm, tonne and s, giving stresses in MPa. The generic aluminium has $E=70,000$ MPa, $\nu=0.33$ and $\rho=2.7\times10^{-9}$ tonne/mm³. This defines elastic stiffness and density. Material strength and temper remain open.

| Representation | Type | Count | Role |
|---|---|---:|---|
| Quadratic quadrilaterals | S8R | 10,540 | Covers, webs, ribs and gear panels |
| Quadratic triangles | S6 | 580 | Parent shell transitions |
| Quadratic beam components | B32R | 8,410 | Caps and rectangular parts of stiffener sections |
| Additional triangles | S6 | 55 | Four wing-side fittings and aft web |
| **Total** | | **19,585** | **Powered baseline** |

M01L supplies 31,540 parent nodes. Its [mesh checks](../WB-02/GFEM/M01L/checks.json) describe the earlier centreline beam mesh. P04 builds the profile parts on those paths. The original centreline beam count should therefore never be added to the 8,410 components.

![Comparison of mixed and all-quadrilateral tip web meshes](figures/detail.png)

*Figure 5.1 — Front web between ribs 26 and 27, before and after mesh revision M01L.*

An independent mid-depth spacing rule placed six intervals between edges with four intervals each. Matching the cap stations through the depth replaced eight quadrilaterals and 28 triangles with 16 quadrilaterals. The perimeter stayed fixed. This is a local topology improvement. A convergence study would require repeating a response calculation on successively refined meshes.

## 5.2 Beam eccentricity

Beam reference paths share the host mesh. Section offsets put each rectangular part at its intended position relative to the shell midsurface. As an example, the family 1 upper stringer foot on a 9 mm skin is $9/2+3.5/2=6.25$ mm inward. The web centroid is $4.5+3.5+40/2=28$ mm inward and the free flange centroid is 49.75 mm inward. See elements 11555, 20001 and 20002 in the [member register](../WB-02/GFEM/M01L/P04/members.csv).

Placing all three centroids on the shell midsurface would preserve their axial areas but omit their parallel-axis contributions. A comparison under a distributed 1 kN upward force at WA27 gave 12.93259 mm for P03 and 12.92120 mm for P04, a change of −0.088%. This [unit-load comparison](../WB-02/GFEM/M01L/P04/stations.csv) isolates a global stiffness change at effectively constant section area. It cannot resolve local crippling.

## 5.3 Boundary and load introduction

The WA01 root set is restrained in degrees of freedom 1–6. This cantilever isolates the exposed wing from centre-box flexibility. Root stresses can be sensitive to the restraint. The static step uses the SPOOLES direct solver and small-displacement kinematics. All cases share one stiffness matrix definition.

![Reference point and connection to the underside of the box](figures/underside.png)

*Figure 5.2 — Engine reference point and wing-side load paths. The orange lines represent constraint relations.*

A load applied directly to a broad patch can conceal how it reaches the ribs and spar. The present model introduces it through separate pins and elastic plates. Six scalar equations connect permissible pin motions to three translations and three rotations of the ERP. The pylon itself has no distributed bending or torsional flexibility. The [fitting definition](../05_Analysis/static/P04-fittings/mesh.csv) includes provisional thicknesses of 12 mm for the plates and 6 mm for the aft web.

## 5.4 Mass reconciliation

![Right wing primary box mass by bay and structural component](figures/mass.png)

*Figure 5.3 — P04 mass before the wing-side fittings were added. Each column represents one bay, whose length varies.*

The [volume sum](../WB-02/GFEM/M01L/P04/mass/assembly.csv) gives 1,622.045 kg per side. Summing nominal shell areas times gauges and beam lengths times areas gives 1,622.033 kg. Upper and lower skins together account for 915.56 kg, about 56% of the box mass. This makes cover thickness an important mass variable.

The 55 added triangles represent a further 6.87 kg per side. Their stiffness is present, while M01 remains unchanged for this comparison. At +2.5g the omitted inertia is approximately 0.169 kN per side. A future mass update must reconcile these plates with the existing propulsion allocation before regenerating loads. [Chapter 8](08-verification.md) records a separate gravity-reaction discrepancy.

## 5.5 Station motion

The [support list](../WB-02/GFEM/M01L/support.csv) identifies the nodes used to recover the movement of each section. The stored matrix for each WA maps their translations to three translations and three rotations. Projecting the rotation vector onto the local span gives twist. Upward movement is $-u_Z$. This removes dependence on the choice of a single leading- or trailing-edge node.

---

[← Chapter 4](04-structure.md) · [Contents](../README.md) · [Chapter 6 →](06-loads.md)
