// Headless-Chrome screenshots of the RadarLab web app (vite preview on :4173).
// usage: NODE_PATH=/tmp/pw/node_modules node web_shots.mjs <outdir>
import { createRequire } from 'module';
const require = createRequire(import.meta.url);
const { chromium } = require('playwright-core');
const out = process.argv[2];
const base = 'http://localhost:4173/';
const browser = await chromium.launch({ executablePath: '/usr/bin/google-chrome', args: ['--headless=new', '--no-sandbox'] });
const page = await browser.newPage({ viewport: { width: 1600, height: 1000 } });
const errors = [];
page.on('pageerror', (e) => errors.push(String(e)));
page.on('console', (m) => { if (m.type() === 'error') errors.push(m.text()); });
async function shot(q, name, waitMs = 2500, full = true) {
  await page.goto(base + q);
  await page.waitForTimeout(waitMs);
  await page.screenshot({ path: `${out}/web_${name}.png`, fullPage: full });
  console.log('shot', name);
}
for (const p of ['automotive', 'drone', 'micro']) {
  await shot(`?preset=${p}&paused`, `${p}_paused`);
  await shot(`?preset=${p}`, `${p}_running`, 6000);
}
for (let n = 0; n <= 8; n++) await shot(`?preset=micro&paused&learn=${n}`, `learn_${n}`, 2000, false);
await shot(`?preset=micro&paused&lang=tr&learn=0`, `learn_0_tr`, 2000, false);
console.log('errors', JSON.stringify(errors));
await browser.close();
