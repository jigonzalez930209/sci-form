#!/usr/bin/env node
// Exercise the browser-parallelism fallback without a browser.
import assert from "node:assert/strict";
import { initParallel } from "../crates/wasm/js/parallel.mjs";

const originalIsolated = globalThis.crossOriginIsolated;
const originalShared = globalThis.SharedArrayBuffer;
let calls = 0;
const init = async (threads) => {
  calls += 1;
  assert.equal(threads, 4);
};

globalThis.crossOriginIsolated = false;
globalThis.SharedArrayBuffer = function SharedArrayBuffer() {};
let status = await initParallel(init, { threads: 4 });
assert.equal(status.parallel, false);
assert.equal(status.threads, 1);
assert.match(status.reason, /crossOriginIsolated/);
assert.equal(calls, 0);

globalThis.crossOriginIsolated = true;
status = await initParallel(init, { threads: 4 });
assert.equal(status.parallel, true);
assert.equal(status.threads, 4);
assert.equal(calls, 1);

status = await initParallel(async () => { throw new Error("worker failed"); }, { threads: 2 });
assert.equal(status.parallel, false);
assert.equal(status.threads, 1);
assert.match(status.reason, /worker failed/);

if (originalIsolated === undefined) delete globalThis.crossOriginIsolated;
else globalThis.crossOriginIsolated = originalIsolated;
if (originalShared === undefined) delete globalThis.SharedArrayBuffer;
else globalThis.SharedArrayBuffer = originalShared;
console.log("PASS: parallel fallback");
