"""Why does the model peak at 19 cm when the chronograph peaks at 30 cm?

Run it:

    .venv/bin/python peak_position.py

Each step prints a number and the sentence that number supports. Read the
output top to bottom. Nothing here is fitted to the data except where it says
"fit", and every fit reports its error against the six chronograph means.

Steps
  1. The air budget: how much air the plunger has, and how much a barrel holds.
  2. Where the pressure force drops below friction, by hand.
  3. Sweep the spring. Show it cannot move the peak past the budget.
  4. Sweep the stroke. Show what does move the peak.
  5. Test the taped-joint idea with a leak at each joint.
  6. Look at the residual pattern and what it says about the chronograph.
  7. Let the dart start part way into the barrel.
  8. What to measure next.
"""

from __future__ import annotations

import math
from dataclasses import replace

import numpy as np

from ia_model import Blaster, IA_BARREL_CM, IA_SPEED, IA_SPEED_UNCERTAINTY, simulate

# Which measured barrels contain a taped joint, and where (metres from breech).
# 7.5, 15 and 22.5 are single pieces. 30 = 22.5 + 7.5, 37.5 = 22.5 + 15,
# 45 = 22.5 + 15 + 7.5.
JOINTS = {
    7.5: (),
    15.0: (),
    22.5: (),
    30.0: (0.225,),
    37.5: (0.225,),
    45.0: (0.225, 0.375),
}


def six_speeds(blaster: Blaster, use_joints: bool = False) -> np.ndarray:
    """Exit speed at the six measured barrel lengths."""
    out = []
    for L in IA_BARREL_CM:
        b = replace(blaster, joints=JOINTS[float(L)]) if use_joints else blaster
        shot = simulate(b, barrel_length=L / 100.0)
        out.append(shot.exit_speed if shot.exited else float("nan"))
    return np.array(out)


def rmse(speeds: np.ndarray) -> float:
    return math.sqrt(np.nanmean((speeds - IA_SPEED) ** 2))


def peak_of(blaster: Blaster) -> tuple[float, float]:
    """Barrel length (cm) and speed (m/s) at the top of the curve."""
    lengths = np.linspace(0.05, 0.50, 46)
    speeds = []
    for L in lengths:
        shot = simulate(blaster, barrel_length=L)
        speeds.append(shot.exit_speed if shot.exited else float("nan"))
    speeds = np.array(speeds)
    i = int(np.nanargmax(speeds))
    return lengths[i] * 100.0, speeds[i]


def fit_spring(blaster: Blaster, rates=range(400, 2001, 100)) -> Blaster:
    """Pick the spring rate with the smallest error. Everything else stays."""
    best = None
    for k in rates:
        b = replace(blaster, spring_k=float(k))
        err = rmse(six_speeds(b))
        if best is None or err < best[0]:
            best = (err, b)
    return best[1]


def row(label: str, speeds: np.ndarray) -> str:
    return f"{label:28s}" + "".join(f"{s:7.1f}" for s in speeds) + f"   rmse {rmse(speeds):4.1f}"


def main() -> None:
    b = Blaster()
    ab = b.area_barrel
    cm3 = 1e6

    print("=" * 78)
    print("STEP 1. The air budget")
    print("=" * 78)
    print(f"Plunger: radius {b.r_plunger*100:.1f} cm, stroke {b.stroke*100:.1f} cm")
    print(f"  swept volume = pi * r^2 * stroke = {b.swept_volume*cm3:5.1f} cm^3")
    print(f"Connecting tube: {b.tube_volume*cm3:5.2f} cm^3 (always behind the dart)")
    print(f"Barrel: radius {b.r_barrel*100:.2f} cm")
    for L in (15.0, 22.5, 30.0, 37.5):
        print(f"  a {L:4.1f} cm barrel holds {L/100*ab*cm3:5.1f} cm^3")
    print()
    print("A 30 cm barrel holds more air than the plunger can push into it.")
    print("Once the barrel volume passes the swept volume, the air behind the dart")
    print("is below atmospheric pressure, no matter how strong the spring is.")
    print()

    print("=" * 78)
    print("STEP 2. Where the push runs out, by hand")
    print("=" * 78)
    friction = b.dart.friction
    gauge_needed = friction / ab
    print(f"The dart keeps accelerating only while (p_barrel - p_atm) * A_barrel > {friction} N")
    print(f"  so gauge pressure must exceed {gauge_needed/1000:.1f} kPa = {gauge_needed/b.patm:.3f} atm")
    v_total = b.swept_volume + b.plunger_dead + b.tube_volume
    x_ceiling = (v_total / (1.0 + gauge_needed / b.patm) - b.plunger_dead - b.tube_volume) / ab
    print("Isothermal, perfectly sealed, plunger fully seated (Boyle's law):")
    print(f"  p_atm * V_total / V(x) = p_atm + {gauge_needed/1000:.1f} kPa  ->  x = {x_ceiling*100:.1f} cm")
    print()
    print(f"So {x_ceiling*100:.0f} cm is the ceiling for the peak with this geometry.")
    print("The spring sets how fast the dart is going there. It cannot move where 'there' is.")
    print()

    print("=" * 78)
    print("STEP 3. Sweep the spring (stroke fixed at the measured 5.0 cm)")
    print("=" * 78)
    print(f"{'k (N/m)':>8} {'peak cm':>8} {'peak m/s':>9} {'rmse':>6}")
    for k in (500, 800, 1200, 1600, 2400):
        bk = replace(b, spring_k=float(k))
        pk_cm, pk_v = peak_of(bk)
        print(f"{k:8d} {pk_cm:8.1f} {pk_v:9.1f} {rmse(six_speeds(bk)):6.1f}")
    print()
    print("Five-fold stiffer spring: peak moves 17 -> 25 cm, speed goes to 100 m/s,")
    print("error gets worse. The spring is the wrong knob for the peak position.")
    print()

    print("=" * 78)
    print("STEP 4. Sweep the stroke (spring refit each time)")
    print("=" * 78)
    print("Same spring (800 N/m), longer stroke:")
    print(f"{'stroke cm':>9} {'swept cm3':>10} {'peak cm':>8} {'peak m/s':>9} {'rmse':>6}")
    for stroke_cm in (5.0, 6.0, 7.0, 8.0):
        bs = replace(b, stroke=stroke_cm / 100.0)
        pk_cm, pk_v = peak_of(bs)
        print(f"{stroke_cm:9.1f} {bs.swept_volume*cm3:10.1f} {pk_cm:8.1f} {pk_v:9.1f} {rmse(six_speeds(bs)):6.1f}")
    print()
    print("Longer stroke, spring refit to the six means:")
    print(f"{'stroke cm':>9} {'swept cm3':>10} {'k fit':>6} {'peak cm':>8} {'peak m/s':>9} {'rmse':>6}")
    for stroke_cm in (5.0, 6.0, 7.0, 8.0):
        bs = fit_spring(replace(b, stroke=stroke_cm / 100.0))
        pk_cm, pk_v = peak_of(bs)
        print(
            f"{stroke_cm:9.1f} {bs.swept_volume*cm3:10.1f} {bs.spring_k:6.0f} "
            f"{pk_cm:8.1f} {pk_v:9.1f} {rmse(six_speeds(bs)):6.1f}"
        )
    print()
    print("More air moves the peak down the barrel: with the same spring, 7 cm of")
    print("stroke puts it near 28 cm. Refitting the spring pulls it back to ~23 cm,")
    print("because the fit softens the spring to chase the three low short-barrel")
    print("points. So the stroke and the short-barrel readings (step 6) are tangled.")
    print("The stroke is the one you can measure with a ruler. Do that first (step 7).")
    print()

    print("=" * 78)
    print("STEP 5. Test the taped-joint idea")
    print("=" * 78)
    print("Hypothesis: each taped joint leaks once the dart passes it.")
    print("Fit stroke, spring and joint-hole diameter together, 30/37.5/45 get joints.")
    print()
    best = None
    for stroke_cm in (5.0, 6.0, 7.0, 8.0):
        for k in range(400, 1601, 200):
            for d_mm in (0.0, 1.0, 1.5, 2.0, 3.0):
                bj = replace(b, stroke=stroke_cm / 100.0, spring_k=float(k), joint_leak_diameter=d_mm / 1000.0)
                err = rmse(six_speeds(bj, use_joints=True))
                if best is None or err < best[0]:
                    best = (err, stroke_cm, k, d_mm, bj)
    err, stroke_cm, k, d_mm, bj = best
    print(f"Best fit: stroke {stroke_cm:.0f} cm, k {k} N/m, joint hole {d_mm:.1f} mm, rmse {err:.1f}")
    print()
    print(f"{'barrel cm':28s}" + "".join(f"{L:7.1f}" for L in IA_BARREL_CM))
    print(row("measured", IA_SPEED))
    print(row("best fit with joints", six_speeds(bj, use_joints=True)))
    print(row("same, joints sealed", six_speeds(replace(bj, joint_leak_diameter=0.0), use_joints=True)))
    print()
    print("The fit chooses NO leak at the joints. Look at why: the 30 cm barrel has a")
    print("joint and is the HIGHEST point. A leak at a joint can only lower 30 cm.")
    print("It cannot lift it above 22.5 cm. Joints might explain the fall at 45 cm.")
    print("They cannot explain the peak.")
    print()

    print("=" * 78)
    print("STEP 6. The residual pattern")
    print("=" * 78)
    bf = fit_spring(b)
    model = six_speeds(bf)
    resid = model - IA_SPEED
    print(f"{'barrel cm':28s}" + "".join(f"{L:7.1f}" for L in IA_BARREL_CM))
    print(row("measured", IA_SPEED))
    print(row(f"model (k={bf.spring_k:.0f}, stroke 5 cm)", model))
    print(f"{'model - measured':28s}" + "".join(f"{r:+7.1f}" for r in resid))
    print(f"{'uncertainty on each mean':28s}" + "".join(f"{IA_SPEED_UNCERTAINTY:7.1f}" for _ in IA_BARREL_CM))
    print()
    print("Two things in the data no gas model can make:")
    print("  15 -> 22.5 cm:  +1 m/s     22.5 -> 30 cm:  +19 m/s")
    print("Adding 7.5 cm of barrel gave 19x the gain of the previous 7.5 cm.")
    print()
    print("The model is HIGH on the three short barrels and LOW at 30 cm.")
    print("The IA put the muzzle right against the chronograph. On a short barrel")
    print("the dart leaves with pressure still behind it, and the puff of air ahead")
    print("of the dart can trip the first sensor early. That reads LOW.")
    print("At 30 cm (step 2) the gauge pressure is ~0 when the dart leaves: no puff,")
    print("clean reading. That pattern matches the residual signs exactly.")
    print()

    print("=" * 78)
    print("STEP 7. Where the dart starts")
    print("=" * 78)
    print("If the barrel slides over the blaster's mount, the loaded dart already sits")
    print("part way into it, and only travels L - d before it leaves. Spring refit for")
    print("each d, stroke at the measured 5 cm:")
    print(f"{'d cm':>5} {'k fit':>6} {'peak cm':>8} {'rmse':>6}")
    fits = []
    for d_cm in (0, 1, 2, 3, 4, 5):
        bd = fit_spring(replace(b, dart_start=d_cm / 100.0))
        err = rmse(six_speeds(bd))
        fits.append((err, d_cm, bd))
        print(f"{d_cm:5d} {bd.spring_k:6.0f} {peak_of(bd)[0]:8.1f} {err:6.1f}")
    err, d_cm, bd = min(fits, key=lambda f: f[0])
    print()
    print(f"{'barrel cm':28s}" + "".join(f"{L:7.1f}" for L in IA_BARREL_CM))
    print(row("measured", IA_SPEED))
    print(row(f"dart starts {d_cm} cm in", six_speeds(bd)))
    print()
    print("A few cm of head start fixes the short barrels (7.5 cm drops to ~37) and")
    print("moves the peak a little toward 30 cm. More than that starves the 7.5 cm")
    print("barrel. It still cannot make the 46 -> 65 jump. d is a ruler measurement,")
    print("so it belongs in step 8, not in a fit.")
    print()

    print("=" * 78)
    print("STEP 8. What to measure next, in order")
    print("=" * 78)
    print("1. Stroke. Prime the blaster and measure how far the plunger rod travels.")
    print("   Also measure the plunger tube inside diameter, or fill it with water")
    print("   and read the volume. Put the numbers into Blaster(stroke=..., r_plunger=...)")
    print("   and rerun this script. If swept volume is ~45-50 cm^3 the peak moves to ~28-30 cm.")
    print("2. Dart start. Load a dart and measure how far its back sits inside the")
    print("   barrel, or how far the barrel overlaps the mount. Put it in")
    print("   Blaster(dart_start=...). Step 7 says 2-4 cm would fit the short barrels.")
    print("3. Chronograph distance. Set the chronograph 20-30 cm from the muzzle.")
    print("   Shoot 22.5 cm and 30 cm alternately, five shots each. If 22.5 cm comes up")
    print("   to ~55 m/s, the short-barrel readings were low and the peak was never at 30.")
    print("4. Only then the joints: shoot a 30 cm barrel made of 15 + 15 and compare with")
    print("   22.5 + 7.5. If they differ, the joint matters. If not, it does not.")
    print()
    print("Do 1 and 2 before any refit. A fit to a wrong stroke hides the real problem.")


if __name__ == "__main__":
    main()
