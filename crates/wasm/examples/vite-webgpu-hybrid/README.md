# WebGPU hybrid benchmark harness

Builds the web WASM package with `experimental-gpu`, runs the CPU, hybrid and GPU
paths for the ESP grid, EHT orbital grid and EHT density grid on water and
benzene, compares the numeric outputs and writes the report contract consumed by
`tests/integration/test_webgpu_harness.js` into
`window.__SCI_FORM_WEBGPU_REPORT__`.

```bash
npm run webgpu:benchmark:build   # WASM + Vite production build
npm run webgpu:test              # Playwright: build, preview, run, write report
npm run webgpu:compare -- --baseline <json> --candidate <json>
```

On a machine without a WebGPU adapter the runner needs
`--allow-no-webgpu --allow-skips`; CPU comparisons still run and the accelerated
modes are reported as `skip` with the fallback note.
