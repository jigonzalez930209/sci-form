#!/usr/bin/env node
// Real-browser check for the COOP/COEP + SharedArrayBuffer contract.
//
// The Node fallback test (test-wasm-parallel-fallback.mjs) covers the
// single-threaded branch. This script loads the actual WASM package in
// Chromium twice: once with COOP/COEP headers (parallel path available) and
// once without them (graceful fallback). It does not require a GPU or a
// pre-populated npm cache beyond the Playwright Chromium binary.
import assert from "node:assert/strict";
import http from "node:http";
import { readFile } from "node:fs/promises";
import { extname, join, normalize } from "node:path";
import { chromium } from "playwright";

const root = process.cwd();
const mime = {
  ".html": "text/html; charset=utf-8",
  ".js": "text/javascript; charset=utf-8",
  ".mjs": "text/javascript; charset=utf-8",
  ".wasm": "application/wasm",
  ".json": "application/json; charset=utf-8",
};

const pageHtml = `<!doctype html>
<meta charset="utf-8">
<script type="module">
  import init, { version } from "/crates/wasm/pkg/sci_form_wasm.js";
  import { initParallel } from "/crates/wasm/js/parallel.mjs";
  try {
    await init();
    const status = await initParallel(async (threads) => {
      globalThis.__threads = threads;
    }, { threads: 2 });
    globalThis.__result = {
      isolated: globalThis.crossOriginIsolated === true,
      shared: typeof globalThis.SharedArrayBuffer !== "undefined",
      status,
      version: version(),
      threads: globalThis.__threads ?? null,
    };
  } catch (error) {
    globalThis.__result = { error: String(error) };
  }
</script>`;

const server = http.createServer(async (req, res) => {
  const url = new URL(req.url, "http://localhost");
  if (url.pathname === "/isolated.html" || url.pathname === "/plain.html") {
    if (url.pathname === "/isolated.html") {
      res.setHeader("Cross-Origin-Opener-Policy", "same-origin");
      res.setHeader("Cross-Origin-Embedder-Policy", "require-corp");
      res.setHeader("Cross-Origin-Resource-Policy", "cross-origin");
    }
    res.writeHead(200, { "Content-Type": mime[".html"] });
    res.end(pageHtml);
    return;
  }
  const safe = normalize(url.pathname).replace(/^(\.\.[/\\])+/, "");
  const path =
    safe.endsWith("/crates/wasm/pkg") || safe.endsWith("/crates/wasm/pkg/")
      ? join(root, "crates/wasm/pkg/sci_form_wasm.js")
      : join(root, safe);
  try {
    const body = await readFile(path);
    res.writeHead(200, {
      "Content-Type": mime[extname(path)] ?? "application/octet-stream",
      "Cross-Origin-Resource-Policy": "cross-origin",
    });
    res.end(body);
  } catch {
    res.writeHead(404);
    res.end("not found");
  }
});

await new Promise((resolve) => server.listen(0, "127.0.0.1", resolve));
const port = server.address().port;
const executablePath = process.env.PLAYWRIGHT_CHROMIUM_EXECUTABLE;
const browser = await chromium.launch({
  headless: true,
  ...(executablePath ? { executablePath } : {}),
});
try {
  const isolated = await browser.newPage();
  await isolated.goto(`http://127.0.0.1:${port}/isolated.html`);
  await isolated.waitForFunction(() => globalThis.__result !== undefined);
  const parallel = await isolated.evaluate(() => globalThis.__result);
  assert.equal(parallel.error, undefined, parallel.error);
  assert.equal(parallel.isolated, true);
  assert.equal(parallel.shared, true);
  assert.equal(parallel.status.parallel, true);
  assert.equal(parallel.status.threads, 2);
  assert.equal(parallel.threads, 2);
  assert.match(parallel.version, /sci-form \d+\.\d+\.\d+/);

  const plain = await browser.newPage();
  await plain.goto(`http://127.0.0.1:${port}/plain.html`);
  await plain.waitForFunction(() => globalThis.__result !== undefined);
  const fallback = await plain.evaluate(() => globalThis.__result);
  assert.equal(fallback.error, undefined, fallback.error);
  assert.equal(fallback.isolated, false);
  assert.equal(fallback.status.parallel, false);
  assert.equal(fallback.status.threads, 1);
  assert.match(fallback.status.reason, /crossOriginIsolated|SharedArrayBuffer/);
  console.log(
    `PASS: browser parallel (isolated=${parallel.status.parallel}, fallback=${fallback.status.reason})`,
  );
} finally {
  await browser.close();
  server.close();
}
