// Two models of one shot, in the browser.
// `simulate` is a line-for-line port of ia_model.simulate for the IA foam dart
// (no leak, no joints, no constitutive solid). `iaShot` is the formula from the
// Physics IA exactly as written in its sample calculation.

export const PATM = 101325;
const R = 287, GAMMA = 1.4, T = 294.15;
const CRIT = (2 / (GAMMA + 1)) ** (GAMMA / (GAMMA - 1));
const CHOKE = (2 / (GAMMA + 1)) ** ((GAMMA + 1) / (2 * (GAMMA - 1)));

// Measured in the IA, plus the estimates ia_model.Blaster uses for the rest.
export const GEOM = {
  rPlunger: 0.015, rBarrel: 0.0064, L0: 0.010681, tubeLength: 0.02,
  dartMass: 0.001, dartLength: 0.036, friction: 1.4,
  plungerMass: 0.015, preload: 0.035, plungerFriction: 0.6, discharge: 0.85, plungerDead: 4e-7,
};
const AP = Math.PI * GEOM.rPlunger ** 2;
const AB = Math.PI * GEOM.rBarrel ** 2;
const TUBE_VOL = GEOM.L0 * AB;
const ORIFICE = TUBE_VOL / GEOM.tubeLength;
export const TUBE_RADIUS = Math.sqrt(ORIFICE / Math.PI);

function flow(pUp, pDown, area, cd) {
  if (area <= 0 || pUp <= pDown || pUp <= 1) return 0;
  const ratio = Math.max(pDown, 1) / pUp;
  const scale = cd * area * pUp * Math.sqrt(GAMMA / (R * T));
  if (ratio <= CRIT) return scale * CHOKE;
  const term = (2 / (GAMMA - 1)) * (ratio ** (2 / GAMMA) - ratio ** ((GAMMA + 1) / GAMMA));
  return term > 0 ? scale * Math.sqrt(term) : 0;
}

/** Time-stepped shot. Lengths in metres, times in seconds, pressures absolute Pa. */
// dartStart: how far into the barrel the loaded dart's rear already sits; it travels barrel - dartStart.
export function simulate({ stroke = 0.05, springK = 800, barrel = 0.6, dartStart = 0, dt = 5e-6, tEnd = 0.08, every = 10 } = {}) {
  const g = GEOM;
  let m1 = PATM * (stroke * AP + g.plungerDead) / (R * T);
  let m2 = PATM * TUBE_VOL / (R * T);
  let x1 = 0, v1 = 0, x2 = 0, v2 = 0;
  const out = { t: [], xp: [], xd: [], vd: [], p1: [], p2: [], exited: false, exitSpeed: 0, exitTime: tEnd };
  const n = Math.floor(tEnd / dt) + 1;
  for (let i = 0; i < n; i++) {
    const p1 = m1 * R * T / Math.max((stroke - x1) * AP + g.plungerDead, 1e-12);
    const p2 = m2 * R * T / Math.max(x2 * AB + TUBE_VOL, 1e-12);
    const force = (p2 - PATM) * AB;
    const squash = force > 0 ? Math.min(force / 1e7, 0.6 * g.dartLength) : 0;
    const friction = g.friction * (1 + 2 * squash / g.dartLength);
    const exit = x2 >= barrel - dartStart && v2 >= 0;
    const stall = x2 > 0.02 && Math.abs(v2) < 0.05 && force <= friction;
    if (i % every === 0 || exit || stall) {
      out.t.push(i * dt); out.xp.push(x1); out.xd.push(x2); out.vd.push(v2); out.p1.push(p1); out.p2.push(p2);
    }
    if (exit) { out.exited = true; out.exitSpeed = v2; out.exitTime = i * dt; break; }
    if (stall) { out.exitTime = i * dt; break; }

    const mdot = flow(p1, p2, ORIFICE, g.discharge) - flow(p2, p1, ORIFICE, g.discharge);
    let a1;
    if (x1 >= stroke - 1e-6 && v1 >= 0) { a1 = 0; v1 = 0; x1 = stroke; }
    else {
      const spring = springK * (stroke + g.preload - x1);
      const net = spring - (p1 - PATM) * AP;
      const drag = Math.abs(v1) <= 1e-4 ? Math.sign(net) * Math.min(Math.abs(net), g.plungerFriction)
        : g.plungerFriction * Math.sign(v1);
      a1 = (net - drag) / g.plungerMass;
    }
    let a2;
    if (Math.abs(v2) <= 1e-3 && Math.abs(force) <= friction) { a2 = 0; v2 = 0; }
    else a2 = (force - (v2 >= 0 ? 1 : -1) * friction) / g.dartMass;

    v1 += dt * a1; x1 += dt * v1; v2 += dt * a2; x2 += dt * v2;
    if (x1 >= stroke) { x1 = stroke; if (v1 > 0) v1 = 0; }
    if (x1 < 0) { x1 = 0; if (v1 < 0) v1 = 0; }
    if (x2 < 0) { x2 = 0; v2 = 0; }
    m1 = Math.max(m1 - mdot * dt, 1e-9);
    m2 = Math.max(m2 + mdot * dt, 1e-9);
  }
  return out;
}

/** The IA formula: instant compression, Boyle's law, v = sqrt(∫a dx). */
export function iaSpeed(x, stroke = 0.05) {
  const g = GEOM;
  const K = PATM * AP * stroke / g.dartMass;
  const B = PATM * AB / g.dartMass + g.friction / g.dartMass;
  return Math.sqrt(Math.max(0, K * Math.log(1 + x / g.L0) - B * x));
}
export function iaPressure(x, stroke = 0.05) {
  return PATM * AP * stroke / ((GEOM.L0 + x) * AB);
}

/** The IA dart's position over time, from dt = dx / v along its own speed curve. */
export function iaShot({ stroke = 0.05, barrel = 0.3, n = 600 } = {}) {
  const out = { t: [0], xd: [0], vd: [0], p2: [iaPressure(0, stroke)], exited: true };
  let t = 0, xPrev = 0, vPrev = 0;
  for (let i = 1; i <= n; i++) {
    const x = barrel * (i / n) ** 2; // fine steps near the breech, where v ~ sqrt(x)
    const v = iaSpeed(x, stroke);
    if (v <= 0) { out.exited = false; break; }
    t += i === 1 ? 2 * x / v : 2 * (x - xPrev) / (v + vPrev);
    out.t.push(t); out.xd.push(x); out.vd.push(v); out.p2.push(iaPressure(x, stroke));
    xPrev = x; vPrev = v;
  }
  out.exitTime = t; out.exitSpeed = out.exited ? vPrev : 0;
  return out;
}

/** Speed at each barrel length from one long shot, as paper_study does. */
export function speedAlong(lengths, opts = {}) {
  const { dartStart = 0, ...rest } = opts;
  const s = simulate({ ...rest, barrel: 0.6, every: 1 });
  return lengths.map(L => { const i = s.xd.findIndex(x => x >= L - dartStart); return i < 0 ? NaN : s.vd[i]; });
}

// Table 3 of the IA. Uncertainty on each mean is ±4 m/s.
export const DATA = { cm: [7.5, 15, 22.5, 30, 37.5, 45], speed: [37, 45, 46, 65, 54, 39], err: 4 };
// Which barrels are taped, and where the tape sits (cm from the breech).
export const JOINTS = { 7.5: [], 15: [], 22.5: [], 30: [22.5], 37.5: [22.5], 45: [22.5, 37.5] };
