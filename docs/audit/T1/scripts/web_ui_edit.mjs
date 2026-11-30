// Drive the target editor: automotive preset, set the point target (#4) to an
// elevated, off-boresight, static position R=30 m, θ=35°, φ=25° (x=15.60, y=22.27, z=12.68),
// and a drone preset target to 30 m altitude; screenshot all panels with MTI on (default).
import { createRequire } from 'module';
const require = createRequire(import.meta.url);
const { chromium } = require('playwright-core');
const out = process.argv[2];
const browser = await chromium.launch({ executablePath: '/usr/bin/google-chrome', args: ['--headless=new', '--no-sandbox'] });
const page = await browser.newPage({ viewport: { width: 1600, height: 1000 } });
async function setTarget(idx, vals) {
  for (const [k, v] of Object.entries(vals)) {
    const card = page.locator('.tcard').nth(idx);
    const inputs = card.locator('input');
    const n = await inputs.count();
    // field order: x, y, z, vx, vy, RCS ... (labels in .field)
    const labels = await card.locator('.tgrid label, .tgrid .field').allTextContents();
    const order = { x: 0, y: 1, z: 2, vx: 3, vy: 4 }[k];
    const inp = inputs.nth(order);
    await inp.fill(String(v));
    await inp.press('Enter');
    await inp.dispatchEvent('change');
  }
}
await page.goto('http://localhost:4173/?preset=automotive');
await page.waitForTimeout(1500);
await setTarget(3, { x: 15.6, y: 22.27, z: 12.68, vx: -1.3, vy: -1.86 });
await page.waitForTimeout(4000);
await page.screenshot({ path: `${out}/web_ui_elevated_offbore_auto.png` });
await page.goto('http://localhost:4173/?preset=drone');
await page.waitForTimeout(1500);
await setTarget(0, { x: 0, y: 40, z: 29, vx: 0, vy: 0 });
await page.waitForTimeout(5000);
await page.screenshot({ path: `${out}/web_ui_drone_hover30m.png` });
await browser.close();
