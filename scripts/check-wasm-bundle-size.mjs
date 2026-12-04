#!/usr/bin/env node
// CI bundle-size gate. Uses Brotli quality 11, the same setting as the npm
// package budget in docs/plan-stage-4.md.
import { readFileSync } from "node:fs";
import { brotliCompressSync, constants } from "node:zlib";

const [file, limitArg] = process.argv.slice(2);
if (!file) {
  console.error("usage: check-wasm-bundle-size.mjs <wasm> [bytes]");
  process.exit(2);
}
const limit = Number(limitArg ?? 500 * 1024);
const raw = readFileSync(file);
const compressed = brotliCompressSync(raw, {
  params: { [constants.BROTLI_PARAM_QUALITY]: 11 },
});
console.log(`${file}: raw=${raw.length} B brotli=${compressed.length} B limit=${limit} B`);
if (compressed.length > limit) {
  console.error(`FAIL: brotli size ${compressed.length} B exceeds ${limit} B`);
  process.exit(1);
}
console.log("PASS");
