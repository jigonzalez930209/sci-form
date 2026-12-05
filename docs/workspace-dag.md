# `sci-form` Workspace DAG (v3.0)

This is the **actual** dependency graph, not the illustrative DAG in the
Stage 4 blueprint. Edges point from a crate to the crates it directly uses.

```text
sci-form-core
  ├── sci-form-ff
  │     ├── sci-form-conformer
  │     └── sci-form-qm
  ├── sci-form-conformer
  ├── sci-form-qm
  └── sci-form-spectroscopy?  (spectroscopy -> dynamics -> qm -> ff -> core)
        sci-form-dynamics -> qm, conformer, ff, core
        sci-form-spectroscopy -> dynamics, qm, ff, core
sci-form (facade) -> all of the above
```

Actual direct edges:

```text
sci-form-core        -> (none)
sci-form-ff          -> core
sci-form-conformer   -> core, ff
sci-form-qm          -> core, ff, conformer
sci-form-dynamics    -> core, ff, conformer, qm
sci-form-spectroscopy-> core, ff, qm, dynamics
sci-form             -> core, ff, conformer, qm, spectroscopy, dynamics
```

## Why three mapping deviations are intentional

The blueprint lists `smarts`/`smirks` under `sci-form-core`, `dispersion` under
`sci-form-ff`, and a sibling `conformer`/`ff` pair. The real code has three
couplings that make the literal mapping cyclic:

1. **`conformer -> ff`**: ETKDG refinement consumes `bounds_ff` and
   `etkdg_3d`. Duplicating them in `conformer` would create two force-field
   implementations.
2. **`smarts/smirks -> conformer`**: the torsion matcher consumes the ETKDG
   `M6TorsionContrib` record; moving the matcher to core would force core to
   depend on the force-field layer.
3. **`dispersion -> qm`**: the D3/D4 implementation consumes xTB/HF kernels.
   Putting it in `ff` would make `ff -> qm` while `qm -> ff` already exists.

`method` (the string/registry planning layer) stays in the facade because it
names items from every domain; the reusable parsing helpers are re-exported by
`core::method`.

The facade preserves every previous `sci_form::*` path; this is verified by
`tests/stage4_facade_parity.rs`.

## Formal status of the blueprint edges

The three edges above are the minimal acyclic realization of the blueprint's
intended ownership.  Inverting any of them creates a compile-time dependency
cycle, so the actual graph in this document is authoritative.  The facade keeps
the public module paths stable regardless of which sub-crate owns the
implementation.
