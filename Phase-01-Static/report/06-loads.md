[Phase 1](../README.md) · WB-02 / v0.1 · Chapter 6 of 9

# 6. External loads and trim

## 6.1 What varies across the 36 cases?

Six [aircraft states](../WB-02/aircraft/frozen/AC-01/cases.csv), three signed normal load factors and two lift laws give 36 combinations. P10 is the +1g reference, P25 the +2.5g positive bending screen and N10 the −1g reversal. These are prescribed study points. No manoeuvre envelope or flight feasibility has been established.

All cases use 150 m/s true airspeed and air density 1.225 kg/m³. Dynamic pressure is $q=\rho V^2/2=13,781.25$ Pa. We change the required lift at constant speed. The quarter-chord pitching couple and thrust therefore remain fixed under the assumptions below. Multiplying the entire +1g load file by 2.5 would incorrectly scale both.

## 6.2 Lift and pitching moment

Let $s$ be semi-span, $S$ gross wing area and $L_W$ the required lift on the **pair** of wings. The right-side lift per metre for the two laws is

$$
\ell_E(y)=\frac{2L_W}{\pi s}\sqrt{1-(y/s)^2},\qquad
\ell_S(y)=\frac{1}{2}\left[\ell_E(y)+\frac{L_W c(y)}{S}\right].
$$

Each integral from centreline to tip equals $L_W/2$. Schrenk averages the ellipse with a chord-proportional distribution. Near a finite tip chord the elliptical term tends to zero more quickly. This can make outboard panels sensitive to the second law even when the root bending moment is smaller.

Strip forces act at their load-weighted centroids along the ruled quarter chord. For the chord term the strips split at the planform kink, so each piece has a linear chord function. A strip from $a$ to $b$ with endpoint chords $c_a,c_b$ has chord-weighted position $a+(b-a)(c_a+2c_b)/[3(c_a+c_b)]$. Combining the two contributions by force preserves the first moment.

The [L07 assumptions](../WB-02/external_loads/config/L07.toml) interpolate quarter-chord coefficients −0.10, −0.09 and −0.08 at root, kink and tip. Integrating $q C_m(y)c(y)^2$ over both wings gives a fixed nose-down couple of −690.498 kN m. The [reference strip ledger](../WB-02/external_loads/runs/L07/applied.csv) preserves these couples separately from the lift.

## 6.3 Propulsion and balancing drag

The [L12 configuration](../WB-02/external_loads/config/L12.toml) records 108.4 kN per engine using the CFM56-5B4 reference-condition maximum continuous rating cited there (EASA E.003, Issue 06, III.6.2). It is a prescribed sensitivity value at the chosen speed. Installed thrust variation with speed, altitude and temperature is outside the model.

Two engines supply 216.8 kN forward. An equal drag acts aft. We allocate 108.4 kN to the whole wing including the centre strip, proportional to projected strip area, and 108.4 kN to the rest of the aircraft along the body axis. The 50% share is provisional. The [drag ledger](../WB-02/external_loads/runs/L12/drag.csv) gives each line of action. Moving a drag force to the lift point adds the couple $(\mathbf r_D-\mathbf r_L)\times\mathbf F_D$.

Thrust acts through the ERP. There is no separate moment there, but the offset from the aircraft CG produces pitch. Engine torque and gyroscopic moments are zero in this study.

## 6.4 Solving the aircraft balance

![AC06 positive manoeuvre showing wing and tail lift, inertia, thrust and drag](figures/trim.png)

*Figure 6.1 — Whole-aircraft force balance. The calculation retains the separate drag arms and free pitching couple.*

With lift positive upward and pitch positive nose-up, the equilibrium equations are

$$
L_W+L_T=nW
$$

$$
(x_W-x_G)L_W+(x_T-x_G)L_T+M_0+M_T+M_D=0.
$$

Substitution gives

$$
L_W=\frac{nW(x_G-x_T)-M_0-M_T-M_D}{x_W-x_T},\qquad L_T=nW-L_W.
$$

Here $x_G$ is loaded CG, $x_W$ the lift-weighted wing reference and $x_T$ the tail reference. $M_0$ is the wing aerodynamic couple. $M_T$ and $M_D$ are moments about the loaded CG.

### L12E-AC06-P25

| Term | Value |
|---|---:|
| Weight $77,000\times9.80665$ | 755.112 kN |
| Required upward resultant $2.5W$ | 1,887.780 kN |
| $x_G$, $x_W$, $x_T$ | −2.65219, −2.99297, −19.62000 m |
| Thrust moment $216.8(0.92616+0.77002)$ | +367.730 kN m |
| Combined drag moment | +2.701 kN m |
| Aerodynamic couple | −690.498 kN m |
| **Wing lift** | **+1,945.721 kN** |
| **Tail lift** | **−57.941 kN** |

The tail pushes down, so the wing carries more than $nW$. Compared with zero thrust and zero drag at the same load factor, the positive propulsion and drag moment reduces required wing lift by 22.279 kN. The calculated wing lift coefficient is 1.1353. See the [complete balance](../WB-02/external_loads/runs/L12/balance.csv) and [powered trim implementation](../WB-02/external_loads/src/l12.py).

## 6.5 Isolating the right wing

For each mass, the signed inertia load is $F_Z=nmg$ in the down-positive frame. Fuel and structure retain their spanwise distributions. The ERP carries $3,000(2.5)(9.80665)=73,549.875$ N down and the gear carries 29,419.95 N down. A negative load factor reverses these forces while thrust continues forward.

Half the wing lift is 972.860 kN. Removing the inboard centre strip leaves 828.294 kN over the exposed box and 8.440 kN over the tip. Subtracting 324.748 kN of right-wing inertia gives **511.986 kN upward at WA01**. The centre strip, tail and body drag affect trim but do not appear in the [276-row solver load file](../WB-02/external_loads/runs/L12/cases/L12E-AC06-P25.csv).

## 6.6 Section loads

![Shear, bending and torsion for AC06 under three manoeuvre combinations](figures/loads.png)

*Figure 6.2 — Right-wing outboard sums. The paired cuts at the engine and gear preserve point-load jumps.*

At each cut, sum the outboard forces and the moments $\mathbf M_i+(\mathbf r_i-\mathbf r_{cut})\times\mathbf F_i$. Project onto the local axes defined in [Chapter 7](07-transfer.md). Across the engine, upward shear rises from 368.003 to 441.552 kN moving outboard. The difference is the 73.55 kN downward engine inertia removed from the free body. At WA27, 7.754 kN of upward load remains because the aerodynamic tip extends past the mesh.

The [signed envelopes](../WB-02/external_loads/runs/L12/envelope.csv) identify which original case produced each extreme. To assess combined loads, return to that case in the [station table](../WB-02/external_loads/runs/L12/stations.csv). Combining unrelated maxima would invent a load state.

---

[← Chapter 5](05-model.md) · [Contents](../README.md) · [Chapter 7 →](07-transfer.md)
