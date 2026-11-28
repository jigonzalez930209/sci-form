import { CASES, OPERATIONS } from './benchmarkCases.js';

const statusElement = document.getElementById('status');
const resultsElement = document.getElementById('results');

const params = new URLSearchParams(window.location.search);
const profile = params.get('profile') || 'smoke';
const iterations = Math.max(1, Number.parseInt(params.get('iterations') || '3', 10));
const onlyCase = params.get('case');
const report = {
  version: 1,
  profile,
  iterations,
  generatedAt: new Date().toISOString(),
  webgpu: { initialized: false, error: null, status: null },
  summary: { passed: 0, completed: 0, skipped: 0, failed: 0 },
  cases: [],
};

function setStatus(text) {
  statusElement.textContent = text;
}

function mean(values) {
  return values.reduce((sum, value) => sum + value, 0) / values.length;
}

function compareArrays(reference, candidate) {
  if (!Array.isArray(reference) || !Array.isArray(candidate)) {
    return { error: 'one of the outputs is not a numeric array' };
  }
  if (reference.length !== candidate.length) {
    return { error: `length mismatch: ${reference.length} vs ${candidate.length}` };
  }
  let maxAbsDiff = 0;
  let sumSq = 0;
  for (let index = 0; index < reference.length; index += 1) {
    const a = reference[index];
    const b = candidate[index];
    if (!Number.isFinite(a) || !Number.isFinite(b)) {
      return { error: `non-finite value at index ${index}` };
    }
    const diff = Math.abs(a - b);
    maxAbsDiff = Math.max(maxAbsDiff, diff);
    sumSq += diff * diff;
  }
  return {
    maxAbsDiff,
    rmsDiff: Math.sqrt(sumSq / Math.max(1, reference.length)),
  };
}

async function timedRun(run, mode) {
  // Warm-up: probes adapter acquisition and compiles kernels before timing.
  await run(mode);
  const timings = [];
  let last = null;
  for (let index = 0; index < iterations; index += 1) {
    const start = performance.now();
    last = await run(mode);
    timings.push(performance.now() - start);
  }
  return { result: last, meanMs: mean(timings) };
}

function extractValues(operationId, result) {
  if (operationId === 'orbital_mesh') {
    return result?.mesh?.vertices ?? [];
  }
  return result?.values ?? [];
}

async function main() {
  setStatus('loading WASM…');
  const wasm = await import('../../../pkg/sci_form_wasm.js');
  await wasm.default();

  try {
    report.webgpu.status = JSON.parse(await wasm.init_webgpu());
    report.webgpu.initialized = Boolean(report.webgpu.status?.initialized);
    report.webgpu.error = report.webgpu.status?.error ?? null;
  } catch (error) {
    report.webgpu.error = String(error?.message ?? error);
  }

  const cases = CASES.filter((testCase) => !onlyCase || testCase.id === onlyCase);
  const operations = profile === 'smoke' ? OPERATIONS.slice(0, 2) : OPERATIONS;

  for (const testCase of cases) {
    setStatus(`embedding ${testCase.label}…`);
    const embedded = JSON.parse(wasm.embed(testCase.smiles, 42));
    if (embedded.error) {
      throw new Error(`${testCase.id}: embed failed: ${embedded.error}`);
    }
    const elements = JSON.stringify(embedded.elements);
    const coords = JSON.stringify(embedded.coords);
    const eht = JSON.parse(wasm.solve_eht(elements, coords, 1.75));
    const orbitalIndex = eht.homo_index ?? 0;

    const caseReport = {
      id: testCase.id,
      label: testCase.label,
      atoms: embedded.num_atoms,
      operations: [],
    };

    for (const operation of operations) {
      const makeRun = (mode) => async () => {
        if (operation.id === 'esp_grid') {
          return JSON.parse(
            await wasm.compute_esp_grid_accelerated(elements, coords, 0.5, 2.0, mode),
          );
        }
        if (operation.id === 'orbital_grid') {
          return JSON.parse(
            await wasm.eht_orbital_grid_accelerated(
              elements,
              coords,
              orbitalIndex,
              0.5,
              2.0,
              mode,
            ),
          );
        }
        return JSON.parse(
          await wasm.eht_density_grid_accelerated(elements, coords, 0.5, 2.0, mode),
        );
      };

      setStatus(`${testCase.label}: ${operation.label} CPU reference…`);
      const cpu = await timedRun(makeRun('cpu'), 'cpu');
      const reference = extractValues(operation.id, cpu.result);
      if (cpu.result.error) {
        throw new Error(`${testCase.id}/${operation.id} CPU failed: ${cpu.result.error}`);
      }

      const operationReport = {
        id: operation.id,
        label: operation.label,
        comparisons: [],
      };

      operationReport.comparisons.push({
        mode: 'cpu',
        status: 'pass',
        backend: cpu.result.backend ?? 'CPU',
        cpuMeanMs: cpu.meanMs,
        modeMeanMs: cpu.meanMs,
        speedupVsCpu: 1,
        maxAbsDiff: 0,
        rmsDiff: 0,
        note: 'CPU reference',
      });

      for (const mode of ['hybrid', 'gpu']) {
        let measured;
        try {
          setStatus(`${testCase.label}: ${operation.label} ${mode}…`);
          measured = await timedRun(makeRun(mode), mode);
        } catch (error) {
          operationReport.comparisons.push({
            mode,
            status: 'fail',
            backend: 'unavailable',
            cpuMeanMs: cpu.meanMs,
            modeMeanMs: null,
            speedupVsCpu: null,
            maxAbsDiff: null,
            rmsDiff: null,
            note: String(error?.message ?? error),
          });
          continue;
        }
        const result = measured.result;
        if (result.error) {
          const status = report.webgpu.initialized ? 'fail' : 'skip';
          operationReport.comparisons.push({
            mode,
            status,
            backend: 'unavailable',
            cpuMeanMs: cpu.meanMs,
            modeMeanMs: measured.meanMs,
            speedupVsCpu: null,
            maxAbsDiff: null,
            rmsDiff: null,
            note: result.error,
          });
          continue;
        }
        const candidate = extractValues(operation.id, result);
        const diff = compareArrays(reference, candidate);
        const usedGpu = Boolean(result.used_gpu);
        const status = diff.error ? 'fail' : usedGpu ? 'pass' : 'skip';
        operationReport.comparisons.push({
          mode,
          status,
          backend: result.backend ?? 'unknown',
          cpuMeanMs: cpu.meanMs,
          modeMeanMs: measured.meanMs,
          speedupVsCpu: measured.meanMs > 0 ? cpu.meanMs / measured.meanMs : null,
          maxAbsDiff: diff.maxAbsDiff ?? null,
          rmsDiff: diff.rmsDiff ?? null,
          note: diff.error ?? (usedGpu ? result.note ?? '' : 'CPU fallback: WebGPU adapter unavailable'),
        });
      }

      caseReport.operations.push(operationReport);
    }
    report.cases.push(caseReport);
  }

  for (const testCase of report.cases) {
    for (const operation of testCase.operations) {
      for (const comparison of operation.comparisons) {
        report.summary.completed += 1;
        if (comparison.status === 'pass') report.summary.passed += 1;
        if (comparison.status === 'skip') report.summary.skipped += 1;
        if (comparison.status === 'fail') report.summary.failed += 1;
      }
    }
  }

  resultsElement.innerHTML = '';
  const table = document.createElement('table');
  table.innerHTML = '<thead><tr><th>case</th><th>operation</th><th>mode</th><th>status</th><th>max |Δ|</th><th>RMS Δ</th></tr></thead>';
  const body = document.createElement('tbody');
  for (const testCase of report.cases) {
    for (const operation of testCase.operations) {
      for (const comparison of operation.comparisons) {
        const row = document.createElement('tr');
        row.innerHTML = `<td>${testCase.id}</td><td>${operation.id}</td><td>${comparison.mode}</td><td>${comparison.status}</td><td>${comparison.maxAbsDiff ?? '—'}</td><td>${comparison.rmsDiff ?? '—'}</td>`;
        body.appendChild(row);
      }
    }
  }
  table.appendChild(body);
  resultsElement.appendChild(table);
  setStatus(
    `completed ${report.summary.completed} comparisons: ${report.summary.passed} passed, ` +
      `${report.summary.skipped} skipped, ${report.summary.failed} failed`,
  );

  report.completed = true;
  window.__SCI_FORM_WEBGPU_REPORT__ = report;
}

main().catch((error) => {
  report.completed = true;
  report.error = String(error?.stack ?? error);
  report.summary.failed = report.summary.completed - report.summary.passed - report.summary.skipped;
  window.__SCI_FORM_WEBGPU_REPORT__ = report;
  setStatus(`failed: ${error?.message ?? error}`);
});
