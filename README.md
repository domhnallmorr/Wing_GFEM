# Wing GFEM

**Phase 1 · Initial static assessment and sizing · Complete**

How does a 77 tonne aircraft produce 4.10 MN m of bending at one wing root, and why does the largest typical cover stress occur in bay 9? This engineering case study follows a powered manoeuvre from aircraft trim to the response of a 19,585-element wing box.

![Right wing shell model showing the spars, ribs, gear extension and fitting web](Phase-01-Static/report/figures/wing.png)

[Read from Chapter 1](Phase-01-Static/report/01-introduction.md) · [Browse all ten chapters](Phase-01-Static/README.md) · [Chapter 10 - Initial sizing](Phase-01-Static/report/10-sizing.md) · [Revised GFEM](Phase-01-Static/sizing/L12E-AC06-P25.inp) · [Original deck](Phase-01-Static/example.inp)

| Study | Status |
|---|---|
| Aircraft, mass and structural definition | Frozen for v0.1 |
| Powered manoeuvres | 36 direct linear static solutions |
| Verification | 972 wing station comparisons passed |
| Initial sizing | Lower skin and stringers resized in bays 9-11 at fixed L12 loads |
| Dynamics and additional loading | Outside this release |

WB-02 is a generic A320-class learning model. The fixed root, prescribed lift distributions, assumed thrust and drag split and generic aluminium properties limit its use. No aircraft-specific performance, design allowables or certification margins are established.

## Phase 1 closing model

The [revised GFEM](Phase-01-Static/sizing/L12E-AC06-P25.inp) carries the same powered +2.5g load as the original example. The additional 11.83 kg per wing is recorded separately pending the next mass and trim update. [Chapter 10](Phase-01-Static/report/10-sizing.md) compares both models and identifies the remaining local peaks.

With the dependencies below installed, generate all 36 revised decks and verify the worked input without a solver.

~~~powershell
python Phase-01-Static/sizing/rebuild.py
~~~

## Reproduce the baseline

Use the repository root in a writable location with a writable parent directory. The reference environment is Windows, Python 3.12.2 and the pinned packages below. The default check needs no solver.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python reproduce.py
```

The runner verifies the [baseline manifest](manifest.json), creates a fresh sibling directory named `wing-v01-*` and prints its path. It rebuilds the six loaded CGs, trim, zero-thrust and powered cases from the frozen mass and aerodynamic inputs, verifies the L12 pack, compares the released source tables and checks all 36 generated inputs against the [original deck hashes](decks.json). It also checks coverage of the saved results. The solver files stay outside this repository.

### Solve the worked example or all cases

Install CalculiX 2.22 with SPOOLES separately. Set `P04_CCX` to the executable on your machine. The example uses one solver process. The optional full run below uses two concurrent single-thread jobs.

```powershell
$env:P04_CCX = 'C:\path\to\ccx_dynamic.exe'
python reproduce.py example
python reproduce.py all --jobs 2
```

Each command starts a new run. Allow about 4 GB of free space for the full set. Recovered files appear under `05_Analysis/static/L12-fittings` in the printed run directory. The example checks the 27 cuts, WA27 vertical motion and peak element-mean von Mises stress. The full run also rebuilds the bay and element envelopes, the governing map and linearity check, and compares bay stresses and pin forces. Use Python with assertions enabled.

The reference executable SHA-256 is `1c1f4ad9392c0a9537e9ff1d7adaf86ea0a6193da5916abb2912ae541e530c10`. Different solver builds, printed output formats or numerical libraries can affect the comparisons. The recovery scripts expect the CalculiX 2.22 expanded mesh and text formats. The example deck is self-contained for readers who only want to inspect or solve one job.

## Reproduction boundary

The study starts from the saved L07 aerodynamic strips, frozen M01 mass data, aircraft definitions, station maps and P04 mesh with the nominal fitting template. CAD construction, remeshing, airfoil generation, the historical gravity checks and PrePoMax export are outside the automated rebuild. The [file guide](Phase-01-Static/README.md) separates historical evidence from current inputs.

The manifest protects baseline analysis inputs, scripts, reference figures and results. Deck hashes normalise line endings to LF. Other manifest hashes use the original file bytes. Keep the included Git attributes. Report Markdown can evolve without changing the numerical baseline. For a new structural revision, retain this release and generate a separately checked set of reference data.

[Engineering decisions](Phase-01-Static/decisions.md) · [Release history](CHANGELOG.md)
