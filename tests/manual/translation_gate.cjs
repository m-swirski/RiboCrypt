// Real-browser check of the private Translation page and the Home unlock box.
//   RC_APP_URL=http://127.0.0.1:7792/ RC_UNLOCK_FILE=<file with the app's dev unlock code> node tests/manual/translation_gate.cjs
// Locked: #Translation shows "Custom access only" and no Translation control or data; the Home page has a
// "Collaborator access" disclosure. After typing the code on Home (Enter), the Translation page renders
// without reload. RC_SHOTS=<dir> saves screenshots. Exit code 1 on any failure.
const { chromium } = require(process.env.RC_PLAYWRIGHT || 'playwright');
const fs = require('fs');
const base = (process.env.RC_APP_URL || 'http://127.0.0.1:7789/').replace(/\/?$/, '/');
const shots = process.env.RC_SHOTS;
let failures = 0;
const check = (ok, msg) => { console.log(`${ok ? 'OK  ' : 'FAIL'} ${msg}`); if (!ok) failures++; };
async function idle(page, ms = 1500, timeout = 90000) {
  await page.waitForFunction(() => window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected(), null, { timeout: 60000 });
  const t0 = Date.now(); let quiet = 0;
  while (Date.now() - t0 < timeout) {
    const busy = await page.evaluate(() => document.documentElement.classList.contains('shiny-busy'));
    quiet = busy ? 0 : quiet + 250; if (quiet >= ms) return; await page.waitForTimeout(250);
  }
}
(async () => {
  const browser = await chromium.launch({ args: ['--no-sandbox'] });
  try {
    const page = await (await browser.newContext({ viewport: { width: 1400, height: 900 } })).newPage();
    await page.goto(base + '#Translation'); await idle(page);
    const gate = page.locator('#translation-gate');
    check(await gate.innerText().then(t => t.includes('Custom access only')), 'locked #Translation shows the notice');
    check(await page.locator('#translation-species').count() === 0, 'locked: no Translation controls');
    const leak = await page.evaluate(() => /Which genes move together|Run differential TE/.test(document.body.innerText));
    check(!leak, 'locked: no Translation page text');
    if (shots) await page.screenshot({ path: `${shots}/translation_locked.png` });
    await page.goto(base + '#home'); await idle(page);
    const box = page.locator('details.rc-unlock');
    check(await box.count() === 1, 'Home has the collaborator access disclosure');
    if (process.env.RC_UNLOCK_FILE) {
      const code = fs.readFileSync(process.env.RC_UNLOCK_FILE, 'utf8').split('\n')[0].trim();
      await box.locator('summary').click();
      await page.fill('#experimental_unlock_code', 'wrong-code'); await page.keyboard.press('Enter'); await idle(page, 800);
      await page.waitForTimeout(700); const st = await page.locator('#experimental_unlock_status').innerText();
      check(st.includes('Wrong'), 'wrong code is refused (' + st + ')');
      await page.waitForTimeout(2500);  // cool-down
      await page.fill('#experimental_unlock_code', code); await page.keyboard.press('Enter'); await idle(page, 800);
      check((await page.locator('#experimental_unlock_status').innerText()).includes('Unlocked'), 'right code unlocks');
      check(await page.inputValue('#experimental_unlock_code') === '', 'box is cleared after unlock');
      if (shots) await box.screenshot({ path: `${shots}/home_unlock.png` });
      await page.evaluate(() => { location.hash = '#Translation'; }); await idle(page, 2000);
      check(await page.locator('#translation-species').count() === 1, 'unlocked: Translation page renders without reload');
      if (shots) await page.screenshot({ path: `${shots}/translation_unlocked.png` });
    }
  } finally { await browser.close(); }
  console.log(failures ? `${failures} failure(s)` : 'all passed');
  process.exit(failures ? 1 : 0);
})();
