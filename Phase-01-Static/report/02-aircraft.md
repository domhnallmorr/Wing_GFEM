[Phase 1](../README.md) · WB-02 / v0.1 · Chapter 2 of 10

# 2. Aircraft definition

## 2.1 Coordinate system

The origin is on the aircraft centreline at the root quarter chord. Positive X points forward, Y to starboard and Z down. A positive moment about Y pitches the nose up. Fuselage station (STA) increases aft from the nose, so a point at STA 16 m has $X=13.630-16=-2.370$ m.

![Model aircraft shown in plan, elevation and front view with dimensional references](figures/three_view.png)

*Figure 2.1 — AG-01 general arrangement. The drawing shows reference CG positions. The manoeuvres use the loaded CG for each aircraft.*

| Parameter | Value | Basis |
|---|---:|---|
| Length / body width | 37.570 / 3.950 m | AG-01 reference envelope |
| Span | 33.927 m | Twice the L02 semi-span |
| Gross projected area | 124.356 m² | Integrated ruled chords including centre strip |
| Aspect ratio | 9.26 | Span squared divided by gross area |
| Mean aerodynamic chord (MAC) | 4.32327 m | Aircraft CG reference |
| MAC leading edge | X = −1.59861 m | Aircraft CG reference |
| Tail area / span | 31.0 m² / 12.450 m | Assumed horizontal tail |
| Tail quarter MAC | STA 33.250 m, X = −19.620 m | Pitch balance reference |
| Fuselage axis | Z = −1.000 m | Non-wing drag line |

The [aircraft geometry](../WB-02/aircraft/frozen/AG-01/geometry.toml) fixes these installation references. AG-01 moved the wing 0.370 m forward relative to the preliminary body layout. Keeping fuselage stations separate from wing coordinates avoids changing the tail arm twice.

## 2.2 Reconstructing the aerodynamic planform

The [L02 definition](../WB-02/external_loads/config/L02.toml) uses straight segments between three stations. The aft dimension is the **leading-edge setback** relative to the centreline leading edge. Subtract it after allowing for the change in quarter chord.

| Section | Y (m) | Chord (m) | Setback (m) | Rise (m) | Quarter-chord X (m) |
|---|---:|---:|---:|---:|---:|
| Centreline | 0 | 7.0518 | 0 | 0 | 0 |
| Kink | 6.3403 | 3.7584 | 3.3006 | 0.5547 | −2.47725 |
| Tip | 16.9635 | 1.4958 | 8.8306 | 1.4841 | −7.44160 |

$$
x_{1/4}(y)=\frac{c(0)-c(y)}{4}-a(y),\qquad z_{1/4}(y)=-h(y)
$$

Here $a$ is setback and $h$ is rise. The leading edge sweeps aft by about 27.5°, the reference line rises at about 5° and the tip-to-root chord ratio is 0.212. Integrating both trapezoids on both sides gives $S=\sum_i(c_i+c_{i+1})\Delta y_i$. The centre strip contributes to lift and pitch balance even though it lies inside the wing root cut.

## 2.3 What belongs on the exposed wing?

[WA01 to WA27](../WB-02/GFEM/frozen/I02/stations.csv) extend from Y = 1.868 m to 16.327 m. The 14.459 m projected structural span ends 0.6365 m short of the aerodynamic tip. The overhang carries lift, drag and secondary mass. Their equivalent forces and moments appear at the last structural station. This explains the small non-zero outboard resultants at WA27.

The right engine and pylon act at $(-0.46767,5.78050,0.92616)$ m. This assumed centre is 1.5 m forward and 1.2 m below the midpoint of the two original forward bracket references. The retracted gear acts at $(-3.88998,2.62500,-0.31683)$ m. Both locations are mass centres. [Chapter 7](07-transfer.md) separates them from the physical points where loads enter the model.

For AC06 the loaded CG is at X = −2.65219 m. Its tail arm is 16.96781 m. The thrust line passes 1.69617 m below this CG. Using the nominal vertical CG on the drawing instead would introduce a pitch moment error.

---

[← Chapter 1](01-introduction.md) · [Contents](../README.md) · [Chapter 3 →](03-mass.md)
