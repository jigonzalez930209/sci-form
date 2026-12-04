// Optional Web Worker parallelism for the full sci-form WASM package.
//
// Threads require SharedArrayBuffer, which browsers only expose when the page
// is cross-origin isolated (COOP/COEP headers). When that is unavailable --
// static hosts, GitHub Pages, file://, most embedded webviews -- the same
// module keeps the single-threaded build working and reports the fallback.

/**
 * Initialize wasm-bindgen-rayon when the environment supports it.
 *
 * @param {(threads: number) => Promise<unknown>} initThreadPool
 *   The wasm-bindgen-rayon `init_thread_pool` export.
 * @param {{threads?: number, force?: boolean}} [options]
 * @returns {Promise<{parallel: boolean, threads: number, reason: string|null}>}
 */
export async function initParallel(initThreadPool, options = {}) {
  const isolated =
    typeof globalThis.crossOriginIsolated !== "undefined" &&
    globalThis.crossOriginIsolated === true;
  const sharedMemory = typeof globalThis.SharedArrayBuffer !== "undefined";
  if (!options.force && (!isolated || !sharedMemory)) {
    return {
      parallel: false,
      threads: 1,
      reason: !sharedMemory
        ? "SharedArrayBuffer is unavailable"
        : "crossOriginIsolated is false (COOP/COEP headers missing)",
    };
  }
  const hardware =
    typeof globalThis.navigator !== "undefined" &&
    Number.isFinite(globalThis.navigator.hardwareConcurrency)
      ? globalThis.navigator.hardwareConcurrency
      : 1;
  const threads = Math.max(1, Math.floor(options.threads ?? hardware));
  if (typeof initThreadPool !== "function") {
    return { parallel: false, threads: 1, reason: "thread pool export is missing" };
  }
  try {
    await initThreadPool(threads);
    return { parallel: threads > 1, threads, reason: null };
  } catch (error) {
    return { parallel: false, threads: 1, reason: String(error) };
  }
}
