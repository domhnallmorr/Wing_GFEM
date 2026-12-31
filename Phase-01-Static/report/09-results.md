[Phase 1](../README.md) · WB-02 / v0.1 · Chapter 9 of 9

# 9. Initial static results

**The first sizing review should start at the WA09 property change, then examine the bay 10 skin peaks and bay 14 front web.** A separate set of cases is needed for the outboard covers and the engine attachments. These conclusions concern where demand is high. Strength margins have yet to be calculated.

## 9.1 Global response

| Case | WA01 upward (kN) | WA01 bending (kN m) | WA01 torsion (kN m) | WA27 upward (mm) | WA27 twist (°) |
|---|---:|---:|---:|---:|---:|
| L12E-AC06-P25 | 511.99 | 4,100.98 | 176.48 | 1,662.02 | 0.975 |
| L12S-AC06-P25 | 476.53 | 3,698.04 | 170.44 | 1,550.04 | 0.866 |
| L12E-AC06-N10 | −193.20 | −1,516.87 | −169.81 | −608.68 | −1.313 |

Changing only the lift law and re-trimming the +2.5g aircraft reduces root bending by 9.8% and WA27 displacement by 6.7%. The largest absolute WA torsion occurs away from the root, at WA08 in the elliptical −1g case, where it reaches −204.31 kN m. This station lies just outboard of the engine fittings. The torsion diagram in [Chapter 6](06-loads.md) shows why the change across the engine matters.

![Motion, cover axial stress and spar shear curves from the 36 solutions](figures/response.png)

*Figure 9.1 — Direct structural responses. Each curve retains one load case across the span.*

The [case summary](../results/cases.csv) pairs source WA01 loads with recovered WA27 motion. The example has a bending rotation of 11.02° as well as a twist of 0.975°. These rotations refer to different axes. See the [complete station histories](../results/motion.csv) before using a single displacement to infer stiffness.

## 9.2 Reading the stress results

For each element the [recovery routine](../WB-02/GFEM/src/l12_recover.py) first takes the arithmetic mean of the six global stress components over the integration points. For a unit longitudinal direction $\mathbf u$ the axial stress is $\mathbf u^T\bar{\boldsymbol\sigma}\mathbf u$. Skins use the mean bounding WA direction, beams use their own axis. For spar shear we project span into the web plane and use a perpendicular in-plane direction $\mathbf v$ to obtain $|\mathbf u^T\bar{\boldsymbol\sigma}\mathbf v|$.

Ribs, gear structure and fitting groups use von Mises stress of the averaged tensor. Averaging the tensor can conceal surface bending or a local integration-point maximum. Bay statistics weight each element equally, including each separate beam part. The median describes a typical element in that group. It is neither an area-weighted section resultant nor a strength allowable.

![Minimum upper and maximum lower axial stresses mapped on the actual skin elements](figures/covers.png)

*Figure 9.2 — Element envelopes. The plotted extremes need not occur simultaneously.*

| Component | Governing bay | Median in L12E-AC06-P25 (MPa) | Interpretation |
|---|---:|---:|---|
| Upper skin | 9 | −264.9 | Compression |
| Upper stringers | 9 | −230.2 | Compression |
| Front / rear upper cap | 9 | −235.4 / −228.1 | Compression |
| Lower skin | 9 | +308.1 | Tension |
| Lower stringers | 9 | +294.2 | Tension |
| Front / rear lower cap | 9 | +272.2 / +230.6 | Tension |
| Front web | 14 | 94.0 | Absolute shear |
| Rear web | 9 | 81.7 | Absolute shear |

Reverse bending puts the lower cover in compression. Its most negative median is −109.47 MPa in bay 9, with −102.15 MPa in the lower stringers. Even though these magnitudes are below the positive-case tensile stresses, local buckling can make compression critical. The [signed bay envelopes](../results/bay_envelopes.csv) retain both directions.

## 9.3 Why the peak moves away from the root

| Lower skin, worked case | Gauge (mm) | 10th percentile (MPa) | Median (MPa) | 90th percentile (MPa) |
|---|---:|---:|---:|---:|
| Bay 8 | 7.5 | 223.4 | 268.1 | 294.8 |
| Bay 9 | 6.5 | 274.7 | 308.1 | 320.3 |
| Bay 10 | 6.5 | 244.8 | 298.9 | 314.3 |

The lower-skin median rises by 14.9% across WA09 as the bending moment decreases. A useful first check is the approximate membrane load per unit width $N=\sigma t$. The two medians give 2,011 and 2,003 N/mm respectively. They differ by less than 0.5%. The thinner skin therefore provides a plausible explanation for much of the stress rise. This comparison uses different element populations and cannot isolate concurrent changes in caps, stringers and the gear load path.

The highest individual element-mean von Mises stress is **354.34 MPa in lower-skin element 11046**, bay 10. Its axial stress is +339.30 MPa. Its volume centroid is near Y = 7.685 m. Upper-skin element 11031 in the same bay reaches −287.23 MPa axially. Review the adjacent elements, surface stresses and mesh sensitivity before treating either value as representative of an entire panel.

The front-web median increases from 80.40 MPa in bay 13 to 93.98 MPa in bay 14. Multiplying by the respective 5 and 4 mm gauges gives approximate shear flows of 402 and 376 N/mm. Here the stress rises while the estimated flow falls. Both web depth and panel dimensions will matter in the stability assessment.

## 9.4 Which cases must be retained?

![Map of governing cases and signed median stresses in ten components over 26 bays](figures/critical_bays.png)

*Figure 9.3 — Governing absolute medians by bay. Colours identify the original cases. Values are rounded after ranking.*

- **Inboard and mid-span covers.** AC06 elliptical +2.5g governs bay 9, but AC05 gives 307.36 MPa in the lower skin, only 0.25% below AC06. Keep both when the mass model changes.
- **Outboard covers.** AC06 Schrenk +2.5g governs both skins in bays 19–26. Lower-skin tension in bay 19 is 144.01 MPa. A ranking based only on root bending would omit this case.
- **Inboard rear web.** The AC02 zero-fuel elliptical +2.5g boundary governs bays 1–4 and 8. This is a useful check on sensitivity to fuel relief.
- **Attachments.** All −1g cases impose the same nominal maximum vertical pin loads. The greatest fitting element-mean von Mises stress is 189.26 MPa in Front8 element 24670 for L12E-AC01-N10. The Schrenk counterpart is within 0.01 MPa. Adjacent wing deformation varies even when the ideal pin reactions agree.
- **Ribs and gear structure.** The peak element means are 125.83 MPa at rib 9, 218.71 MPa in the upper gear cover and 142.54 MPa at the false spar, all in the worked case. These are flight loads on a model with retracted gear.

The [ranking table](../results/critical_bays.csv) includes the runner-up at each location. The [component peaks](../results/component_peaks.csv) and [individual element envelopes](../results/elements.csv) preserve a separate record of local extremes.

## 9.5 Local stress envelopes

Figures 9.4–9.11 compare two ways of reading the same 36 direct solutions. The **left** plot calculates stress from each element's mean tensor. The **right** plot retains the most severe integration point in each element. Both methods envelope the cases independently. Select a plot to open it at full resolution.

Red marks compression or tension magnitudes **above 300 MPa** on the covers and stringers, and shear **above 150 MPa** on the spar webs. These are review thresholds. They do not establish failure or reserve factors. The axes and property changes can be compared with the [initial property maps](04-structure.md#44-properties-applied-to-the-mesh).

### 9.5.1 Upper and lower covers

Figure 9.2 shows stress along the local span. The following plots use the minimum principal stress for upper-cover compression and the maximum principal stress for lower-cover tension. The colour scale shows magnitude. The tables retain the stress sign.

| Skin | Element mean (MPa) | Integration point (MPa) | Elements above 300 MPa in magnitude, mean / point |
|---|---:|---:|---:|
| Upper, minimum principal | −293.7 | −459.7 | 0 / 15 of 3,827 |
| Lower, maximum principal | +345.8 | +512.8 | 201 / 324 of 3,199 |

*Figure 9.4 — Upper cover, minimum principal stress in compression.*

| Element-mean tensor | Integration-point extreme |
|---|---|
| [![Upper cover, minimum principal stress in compression, element mean](figures/upper_mean.png)](figures/upper_mean.png) | [![Upper cover, minimum principal stress in compression, integration point](figures/upper_point.png)](figures/upper_point.png) |
*Figure 9.5 — Lower cover, maximum principal stress in tension.*

| Element-mean tensor | Integration-point extreme |
|---|---|
| [![Lower cover, maximum principal stress in tension, element mean](figures/lower_mean.png)](figures/lower_mean.png) | [![Lower cover, maximum principal stress in tension, integration point](figures/lower_point.png)](figures/lower_point.png) |

Both peaks occur in bay 10 under L12E-AC06-P25, at upper element 11031 and lower element 11046. The upper cover only crosses the review threshold when individual integration points are retained. The lower cover exceeds it over a wider area even after averaging. Inspect the local stress variation at both elements before applying the peak values to panel sizing.

[Upper skin data](../results/upper_principal.csv) · [Lower skin data](../results/lower_principal.csv)

### 9.5.2 Upper and lower stringers

The principal stress plots allow the critical direction to vary. The axial plots resolve the tensor along each beam. Each coloured segment represents the most severe section part on that segment, so the foot, web and free flange do not count as separate stringers.

| Stringer measure | Element mean (MPa) | Integration point (MPa) | Segments above 300 MPa in magnitude, mean / point |
|---|---:|---:|---:|
| Upper minimum principal | −273.9 | −289.6 | 0 / 0 of 1,670 |
| Upper axial compression | −273.9 | −289.4 | 0 / 0 of 1,670 |
| Lower maximum principal | +336.7 | +362.1 | 118 / 159 of 1,324 |
| Lower axial tension | +336.0 | +361.6 | 116 / 156 of 1,324 |

*Figure 9.6 — Upper I stringers, minimum principal stress.*

| Element-mean tensor | Integration-point extreme |
|---|---|
| [![Upper I stringers, minimum principal stress, element mean](figures/upper_stringers_principal_mean.png)](figures/upper_stringers_principal_mean.png) | [![Upper I stringers, minimum principal stress, integration point](figures/upper_stringers_principal_point.png)](figures/upper_stringers_principal_point.png) |
*Figure 9.7 — Upper I stringers, axial compression.*

| Element-mean tensor | Integration-point extreme |
|---|---|
| [![Upper I stringers, axial compression, element mean](figures/upper_stringers_axial_mean.png)](figures/upper_stringers_axial_mean.png) | [![Upper I stringers, axial compression, integration point](figures/upper_stringers_axial_point.png)](figures/upper_stringers_axial_point.png) |
*Figure 9.8 — Lower T stringers, maximum principal stress.*

| Element-mean tensor | Integration-point extreme |
|---|---|
| [![Lower T stringers, maximum principal stress, element mean](figures/lower_stringers_principal_mean.png)](figures/lower_stringers_principal_mean.png) | [![Lower T stringers, maximum principal stress, integration point](figures/lower_stringers_principal_point.png)](figures/lower_stringers_principal_point.png) |
*Figure 9.9 — Lower T stringers, axial tension.*

| Element-mean tensor | Integration-point extreme |
|---|---|
| [![Lower T stringers, axial tension, element mean](figures/lower_stringers_axial_mean.png)](figures/lower_stringers_axial_mean.png) | [![Lower T stringers, axial tension, integration point](figures/lower_stringers_axial_point.png)](figures/lower_stringers_axial_point.png) |

The upper peak lies in the foot of S10 in bay 9 (element 12131). The lower peak moves along the foot of S8 from bay 8 for the mean tensor (element 14113) to bay 6 for the integration-point result (element 14104). Both measures identify the same locations under L12E-AC06-P25. The lower stringer review should therefore extend inboard of the WA09 property change.

[Stringer data by section part](../results/stringer_stresses.csv) · [Beam and section register](../WB-02/GFEM/M01L/P04/members.csv)

### 9.5.3 Front and rear spar webs

The local web axes are the projected span direction $u$ and the perpendicular in-plane direction $v$. Direct shear is $|\tau_{uv}|$. Maximum in-plane shear includes the difference between the two normal stresses and corresponds to half the difference between the two in-plane principal stresses.

$$
\tau_{\max,\mathrm{plane}}=\sqrt{\left(\frac{\sigma_u-\sigma_v}{2}\right)^2+\tau_{uv}^2}
$$

The calculation uses the two-dimensional stress tensor projected into the web plane. The plots exaggerate the vertical scale. Both spar views run from root to tip.

| Web and measure | Element mean (MPa) | Integration point (MPa) | Bay | Element |
|---|---:|---:|---:|---:|
| Front, maximum in-plane | 146.2 | 170.5 | 9 | 9584 |
| Rear, maximum in-plane | 143.3 | 160.6 | 9 | 9600 |
| Front, direct | 98.8 | 100.5 | 14 | 9857 |
| Rear, direct | 92.9 | 98.2 | 9 | 9597 |

*Figure 9.10 — Maximum in-plane shear in the front and rear spar webs.*

| Element-mean tensor | Integration-point extreme |
|---|---|
| [![Maximum in-plane shear in the front and rear spar webs, element mean](figures/spar_maxshear_mean.png)](figures/spar_maxshear_mean.png) | [![Maximum in-plane shear in the front and rear spar webs, integration point](figures/spar_maxshear_point.png)](figures/spar_maxshear_point.png) |
*Figure 9.11 — Direct shear magnitude in the front and rear spar webs.*

| Element-mean tensor | Integration-point extreme |
|---|---|
| [![Direct shear magnitude in the front and rear spar webs, element mean](figures/spar_direct_mean.png)](figures/spar_direct_mean.png) | [![Direct shear magnitude in the front and rear spar webs, integration point](figures/spar_direct_point.png)](figures/spar_direct_point.png) |

All four extrema occur under L12E-AC06-P25. Nine front-web elements and two rear-web elements exceed 150 MPa in maximum in-plane shear at integration points. No direct shear value reaches that threshold. On the front spar, the maximum in-plane value identifies combined stress in bay 9, while the largest direct shear occurs in bay 14. Use the direct component for the shear-flow comparison in Section 9.3 and recover the simultaneous normal stresses for a combined panel check.

[Spar web data](../results/spar_shear.csv)

The four linked data sets identify the governing case for each measure and the integration point for each local peak. The [full reproduction run](../../README.md#solve-the-worked-example-or-all-cases) regenerates these tables and all 16 plots from the solver output.

## 9.6 Handover to initial sizing

Retain this release as the comparison point. Establish material specifications, load levels and failure criteria before calculating reserve factors. Recover simultaneous panel loads from the original cases, including compression and shear, then assess skin stability, stringer crippling and column behaviour, cap strength and web buckling. Review the attachment geometry separately before assigning local fitting allowables.

After any gauge or profile change, update stiffness and mass together, repeat trim and all 36 analyses, and compare mass, deflection, governing cases and reserve factors with this baseline. Chapter 10 will record that iteration.

---

[← Chapter 8](08-verification.md) · [Contents](../README.md) · [Decision log](../decisions.md)
