# Release history

## Phase 1 closeout - 31 December 2026

Chapter 10 records the fixed-load sizing of the lower cover in bays 9-11. The revised powered GFEM, 36-case deck generator, before-and-after figures and comparison data accompany the chapter. The original example and numerical references remain available for comparison. Updated inertia and trim, gust loads and strength margins remain open.

## v0.1 · 31 December 2026

Initial unsized WB-02 baseline. Captures AG-01 geometry, AC-01 aircraft states, AM-01 and AM-02 mass groups, M01 wing masses, M01L mesh, P04 sections, nominal triangular fittings and the L12 powered manoeuvres.

- Nine illustrated technical chapters and an engineering decision log.
- All 36 powered source cases, an executable example deck and generation scripts for the full set.
- Direct solution summaries, signed envelopes, element results and equilibrium checks.
- Frozen starting records, reference hashes and a clean-copy reproduction workflow.

The released results derive from the original 36 direct solves. Packaging checks regenerated all decks, repeated the L12E-AC06-P25 solver run and recomputed summary envelopes and linearity from the stored direct responses. Raw solver output and OEM source documents are excluded.

The original baseline precedes the sizing exercise. No reserve factors were calculated.
