# Phase 1 · Initial static assessment and sizing

[Project home and reproduction](../README.md) · [Decision log](decisions.md) · [Results tables](results/)

**Phase 1 is complete.** Chapters 1–9 document the original v0.1 model. Chapter 10 records the revised lower cover. Follow L12E-AC06-P25 through the chapters, then compare its response with the other 35 manoeuvres.

| Chapter | Engineering question |
|---|---|
| [1. Introduction](report/01-introduction.md) | What can we learn from a static wing model? |
| [2. Aircraft definition](report/02-aircraft.md) | Where are the reference axes, load lines and model boundaries? |
| [3. Aircraft mass model](report/03-mass.md) | How are fuel, payload and installed masses accounted for? |
| [4. Wing structural definition](report/04-structure.md) | How do gauges, profiles and runouts vary along the span? |
| [5. Finite element model](report/05-model.md) | How do the shell mesh, eccentric beams and fittings represent the structure? |
| [6. External loads and trim](report/06-loads.md) | How are lift, tail load and section resultants obtained? |
| [7. Load application](report/07-transfer.md) | How do forces and moments reach the intended nodes? |
| [8. Verification](report/08-verification.md) | Which checks passed and which assumptions remain open? |
| [9. Initial static results](report/09-results.md) | Which cases and regions should inform sizing? |
| [10. Initial sizing of the lower cover](report/10-sizing.md) | How much does extending the bay 8 properties reduce tension, and where do peaks remain? |

![Cover axial stress envelopes across 36 cases](report/figures/covers.png)

[Cover, stringer and spar stress comparisons](report/09-results.md#95-local-stress-envelopes) · [Spar shear data](results/spar_shear.csv) · [Stringer stress data](results/stringer_stresses.csv)

## File guide

| Record | Purpose |
|---|---|
| [Aircraft](WB-02/aircraft/) | Geometry, six configurations, empty mass, group locations and first moments |
| [M01](WB-02/mass_model/frozen/M01/mass_model/) | Frozen wing ledger, volumes, secondary structure and systems distributions |
| [B01 and I02](WB-02/GFEM/frozen/) | Inboard geometry, section coordinates, interface datums and stringer runs |
| [M01L and P04](WB-02/GFEM/M01L/) | Parent mesh in the P04 deck, station operators, profiles and volume checks |
| [Fittings](05_Analysis/static/P04-fittings/) | Zero-thrust P25 template, mesh definition and separate historical checks |
| [Load generation](WB-02/external_loads/src/) | L08 trim, L09 mass distribution, L11 signed manoeuvres and L12 powered trim |
| [L12](WB-02/external_loads/runs/L12/) | Active source cases, station cuts, drag and equilibrium ledgers |
| [GFEM scripts](WB-02/GFEM/src/) | Load mapping, batch solve, recovery, section integration and envelope extraction |
| [Original input](example.inp) | Baseline AC06 elliptical +2.5g deck |
| [Phase 1 closing input](sizing/L12E-AC06-P25.inp) | Revised GFEM under the same loads, with [input generator](sizing/rebuild.py) and [comparison tables](sizing/) |
| [Case table](results/cases.csv) | Root resultants, WA27 motions and highest element-mean equivalent stress per case |
| [Bay data](results/bays.csv) | Signed 10th, 50th and 90th percentiles by group and case |
| [Critical locations](results/governing.csv) | Governing bay statistics and runner-up cases |
| [Elements](results/elements.csv) | Axial, shear or equivalent stress extremes by element, plus peak von Mises |
| [Pins](results/pins.csv) | Loads on the wing, in kN |
| [Verification](results/checks.csv) | Free-node, pin and root errors, supplemented by [section checks](results/sections.csv) and [linearity](results/linearity.csv) |

## Working with the release

The folder names preserve relative paths used by the engineering scripts. The [runner](../reproduce.py) copies the necessary inputs into a fresh run directory. It recomputes AM-02 from the published component data. The publication version of the mass check uses the two relevant AM-01 dependency hashes plus the release manifest in place of the original CAD and drawing checks. The archived AM-01 manifest records the original development files for provenance.

The rebuild starts from L07 strips. L08, L09 and L11 tables and the L12 load ZIP are created during the run. The two P04 decks serve different purposes. The parent deck supplies mesh information. The P25 fitting deck supplies the structural and constraint cards before its original step is replaced. Both the original and revised example inputs contain the powered step.

Some historical scripts are imported for individual functions. Their standalone development workflows require the original workspace. The M01 snapshot retains duplicate inputs required by its internal file hashes. An older S01 note is stored as plain text and restored to its historical name inside each run. Its old references describe that earlier development environment.

The [figure generator](figures.py) recreates the cutaway, trim diagram, section loads, check plot and cover contours. Run it in a separate copy when revising the publication because graphics libraries can change image hashes. Other illustrations are retained exports from the model development and solver post-processing.

**Next load revision.** Include the added 11.83 kg per wing in the mass distribution, update trim and review the gust response before further sizing.
