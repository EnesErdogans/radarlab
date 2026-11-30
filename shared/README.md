# shared/ — hand-authored inputs read by both engines (docs/design/3d.md §6.3)

Ownership: the Python agent (P) edits this folder; the TypeScript agent (T) only reads it.
`golden/` stays Python-generated; `shared/` is the single source of truth for hand-written data.

| file | content | design ref |
|---|---|---|
| `materials.json` | material library (ε models + source + quality) | §3 |
| `schema/material.schema.json` | JSON schema of `materials.json` | §3.1 |
| `presets.json`, `targets.json`, `gait_boulic.json`, other schemas | added in G1 | §6.3 |

Units: SI (m, s, S/m); frequencies in model parameters are GHz where the field name says so
(`fGHz`, `fRelaxGHz`, `validGHz`); angles in rad unless a field ends in `Deg`.
Permittivity convention: e^{+jωt}, ε = ε' − jε'', stored as `[re, im]` with im ≤ 0.
Every material entry must cite its `source` and give a `quality` (measured | cited-range | estimate).

Loading:
- Python: `radarlab.shared.load_shared("materials.json")` (or `load_materials()`). It reads
  `Path(radarlab.__file__).parents[3]/"shared"` and falls back to the packaged copy
  `python/src/radarlab/_shared/`, which `python/scripts/sync_shared.py` keeps byte-identical
  (checked by `python/tests/test_shared.py`). Run the sync script after every edit here.
- TS: `import materials from '../../shared/materials.json'` (tsconfig `resolveJsonModule`,
  vite `server.fs.allow: ['..']`).
