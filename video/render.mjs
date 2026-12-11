// Render scene.html frame-by-frame with headless Chromium and pipe PNGs into ffmpeg.
// usage: node render.mjs [out.mp4] [fps] [tStart] [tEnd]
import { chromium } from 'playwright-core';
import { spawn } from 'node:child_process';
import os from 'node:os';
import path from 'node:path';

const out = process.argv[2] || 'sci-form-linkedin.mp4';
const fps = +(process.argv[3] || 30);
const exe = path.join(os.homedir(), '.cache/ms-playwright/chromium-1255/chrome-linux64/chrome');
const browser = await chromium.launch({ executablePath: exe, args: ['--disable-gpu-vsync', '--font-render-hinting=none'] });
const page = await browser.newPage({ viewport: { width: 1080, height: 1350 }, deviceScaleFactor: 1 });
page.on('pageerror', e => { console.error('PAGE ERROR', e); process.exit(1); });
await page.goto('file://' + path.resolve(process.env.SCENE || 'scene.html'));
await page.waitForFunction(() => window.render && window.TOTAL);
const total = await page.evaluate(() => window.TOTAL);
const t0 = +(process.argv[4] || 0), t1 = +(process.argv[5] || total);
const n = Math.round((t1 - t0) * fps);
const audio = process.argv[6];
const ff = spawn('ffmpeg', ['-y', '-loglevel', 'error', '-f', 'image2pipe', '-framerate', String(fps), '-i', '-',
  ...(audio ? ['-i', audio, '-shortest', '-c:a', 'aac', '-b:a', '192k'] : []),
  '-c:v', 'libx264', '-preset', 'medium', '-crf', '21', '-maxrate', '10M', '-bufsize', '20M', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', out], { stdio: ['pipe', 'inherit', 'inherit'] });
for (let i = 0; i < n; i++) {
  const t = t0 + i / fps;
  await page.evaluate(t => window.render(t), t);
  const buf = await page.locator('canvas').screenshot({ type: 'png' });
  if (!ff.stdin.write(buf)) await new Promise(r => ff.stdin.once('drain', r));
  if (i % 150 === 0) console.log(`frame ${i}/${n}  t=${t.toFixed(1)}s`);
}
ff.stdin.end();
await new Promise(r => ff.on('close', r));
await browser.close();
console.log('done', out, total.toFixed(1) + 's');
