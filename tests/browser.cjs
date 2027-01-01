// Optional browser check. Reuses an installed Playwright and Chromium.
const { chromium } = require("playwright");
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const { pathToFileURL } = require("node:url");
const path = require("node:path");
const { spawnSync } = require("node:child_process");

async function run() {
  const browser = await chromium.launch({headless:true, executablePath:process.env.KLARA_CHROME});
  try {
    console.log("Chromium", browser.version());
    for (const width of [1280, 390, 320, 768]) {
      const page = await browser.newPage({viewport:{width, height:980}, acceptDownloads:true, offline:true});
      page.setDefaultTimeout(5000);
      const errors = [];
      page.on("pageerror", err => errors.push(err.message));
      page.on("request", req => { if (!req.url().startsWith("file:")) errors.push("Unexpected request"); });
      const shot = async name => {
        const overflow = await page.evaluate(() => document.documentElement.scrollWidth - window.innerWidth);
        assert.ok(overflow <= 0, name+" overflows by "+overflow+" pixels at "+width);
        if (process.env.KLARA_SHOTS && [1280,390].includes(width)) {
          await page.screenshot({path:path.join(process.env.KLARA_SHOTS, name+"-"+width+".png"),fullPage:true});
        }
      };
      async function download(selector, example) {
        const [item] = await Promise.all([page.waitForEvent("download"), page.click(selector)]);
        const file = await item.path();
        const args = example ? ["replay","klara_verify/examples/"+example+".json",file] : ["verify",file];
        const check = spawnSync(process.env.PYTHON || "python3", ["-B","-m","klara_verify",...args], {
          timeout:10000,encoding:"utf8"
        });
        const verdict = JSON.parse(check.stdout);
        assert.equal(check.status,example ? 0 : 1);
        if (example) assert.equal(verdict.status,"matched");
        else assert.equal(verdict.code,"lower_bound");
        return JSON.parse(await fs.readFile(file, "utf8"));
      }
      await page.goto(pathToFileURL(path.resolve("index.html")).href);
      assert.equal(await page.textContent("#result"),"10/11");
      await shot("certificate");
      await page.focus("#mix");
      await page.keyboard.press("Home");
      for (let i=0;i<=11;i++) {
        assert.equal(await page.textContent("#state"),i===8 ? "Verified" : "Rejected");
        if(i===7) assert.equal((await download("#packet")).certificate.mix[0].mass, "7/11");
        await page.focus("#mix");
        await page.keyboard.press("ArrowRight");
      }
      await page.click("#optimal");
      assert.equal(await page.textContent("#state"),"Verified");
      await page.click('[aria-controls="faults"]');
      await shot("faults");
      for (const [selector,count] of [["#cover-set",11],["#ineq-set",8]]) {
        await page.click(selector);
        const items = page.locator("#edits button");
        assert.equal(await items.count(),count);
        for(let i=0;i<count;i++){
          await items.nth(i).click();
          assert.equal(await page.textContent("#want"),await page.textContent("#seen"));
          assert.equal(await page.textContent("#edit"),await items.nth(i).locator("span").textContent());
        }
        assert.equal((await download("#receipt",count===11?"sensors":"inequalities")).trials.length,count);
      }
      await page.click('[aria-controls="map"]');
      await page.click("#toggle-mix");
      assert.match(await page.textContent("#maptext"),/enumeration table/);
      await page.click("#toggle-table");
      assert.equal(await page.textContent("#lost"),"2 to review");
      assert.deepEqual((await download("#mapdownload","map")).review,["lower","optimum"]);
      await shot("map");
      await page.click("#restore");
      assert.equal(await page.textContent("#lost"),"0 to review");
      for(const tab of ["map","faults","certificate"]){
        await page.click('[aria-controls="'+tab+'"]');
        await page.click("#"+tab+" summary");
        assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=window.innerWidth));
      }
      assert.deepEqual(errors,[]);
      console.log("Passed at",width,"px. All slider states, both fault sets, withdrawal, restore, layout and 4 downloads checked in Python. No external requests.");
      await page.close();
    }
  } finally { await browser.close(); }
}
run().catch(error => { console.error(error); process.exitCode = 1; });
