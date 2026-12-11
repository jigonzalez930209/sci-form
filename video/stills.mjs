import { chromium } from 'playwright-core';
import os from 'node:os'; import path from 'node:path'; import fs from 'node:fs';
const exe = path.join(os.homedir(), '.cache/ms-playwright/chromium-1255/chrome-linux64/chrome');
const b = await chromium.launch({ executablePath: exe });
const p = await b.newPage({ viewport: { width: 1080, height: 1350 } });
const errs = []; p.on('pageerror', e => errs.push(String(e))); p.on('console', m => m.type() === 'error' && errs.push(m.text()));
await p.goto('file://' + path.resolve(process.env.SCENE || 'scene.html'));
await p.waitForFunction(() => window.render).catch(() => {});
console.log('TOTAL', await p.evaluate(() => window.TOTAL), errs);
fs.mkdirSync('stills', { recursive: true });
for (const t of process.argv.slice(2).map(Number)) {
  try { await p.evaluate(t => window.render(t), t); } catch (e) { console.log('ERR at', t, String(e).slice(0, 300)); }
  await p.locator('canvas').screenshot({ path: `stills/t${t}.png` });
}
console.log(errs.join('\n')); await b.close();
