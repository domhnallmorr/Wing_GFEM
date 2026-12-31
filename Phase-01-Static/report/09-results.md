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

## 9.5 Handover to initial sizing

Retain this release as the comparison point. Establish material specifications, load levels and failure criteria before calculating reserve factors. Recover simultaneous panel loads from the original cases, including compression and shear, then assess skin stability, stringer crippling and column behaviour, cap strength and web buckling. Review the attachment geometry separately before assigning local fitting allowables.

After any gauge or profile change, update stiffness and mass together, repeat trim and all 36 analyses, and compare mass, deflection, governing cases and reserve factors with this baseline. Chapter 10 will record that iteration.

---

[← Chapter 8](08-verification.md) · [Contents](../README.md) · [Decision log](../decisions.md)
