// node docs/launcher/model.test.mjs
// The JS port must match ia_model.simulate. Reference numbers are its printed exit speeds.
import assert from "node:assert/strict";
import { simulate, iaSpeed, iaShot, DATA } from "./model.js";

const cases = [
  [{ stroke: 0.05, springK: 800 }, [47.75, 57.89, 58.55, 55.25, 49.58, 40.25]],
  [{ stroke: 0.08, springK: 400 }, [37.78, 49.44, 52.69, 51.68, 48.05, 42.7]],
  [{ stroke: 0.05, springK: 800, dartStart: 0.03 }, [37.08, 55.6, 58.93, 56.9, 52.17, 44.55]],
];
for (const [opts, want] of cases) {
  const got = DATA.cm.map(cm => simulate({ ...opts, barrel: cm / 100 }).exitSpeed);
  got.forEach((v, i) => assert.ok(Math.abs(v - want[i]) < 0.05, `${JSON.stringify(opts)} ${DATA.cm[i]} cm: ${v} vs ${want[i]}`));
}
// IA sample calculation terms: 3581.1 ln(0.085681) - 13038.5(0.075) - 1400(0.075) + 16255.7 = 6373 -> 79.8 m/s.
// (The IA prints 84; its own terms give 79.8.)
assert.ok(Math.abs(iaSpeed(0.075) - 79.8) < 0.2, `IA v(7.5 cm) = ${iaSpeed(0.075)}`);
// The IA dart's travel time must end at the muzzle with the formula's speed.
const s = iaShot({ barrel: 0.3 });
assert.ok(Math.abs(s.xd.at(-1) - 0.3) < 1e-9 && Math.abs(s.exitSpeed - iaSpeed(0.3)) < 1e-9);
console.log("model.js matches ia_model.py");
