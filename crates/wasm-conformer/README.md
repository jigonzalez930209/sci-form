# @sci-form/conformer

Lightweight, JSON-free WebAssembly build of sci-form's conformer generation
and UFF force-field paths. For the full quantum/spectroscopy suite use the
`sci-form-wasm` package.

```js
import init, { embed_typed, compute_uff_energy_typed } from '@sci-form/conformer';
await init();
const result = embed_typed('CCO', 42n);
const coords = result.coords; // Float64Array
const energy = compute_uff_energy_typed('CCO', coords);
```
