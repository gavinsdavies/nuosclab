// Run the web app's self-checks under Node:  node tools/check_web.mjs
import * as core from "../web/core.js";
import { CHECKS, speed } from "../web/checks.js";

await core.init();
let bad = 0;
for (const [name, , run] of CHECKS) {
  const r = run();
  bad += !r.ok;
  console.log(`${r.ok ? "ok  " : "FAIL"} ${name}: ${r.text}`);
}
console.log(`     ${(speed() / 1e6).toFixed(0)} million probabilities per second`);
process.exit(bad ? 1 : 0);
