# Why the model peaks at 19 cm and the chronograph at 30 cm

Run `python peak_position.py`. It prints every number below and the step that produced it.

## The short version

The peak position is set by how much air the plunger has, not by the spring.

| | cm³ |
| --- | ---: |
| Plunger swept volume, π·1.5²·5.0 | 35.3 |
| 22.5 cm barrel | 29.0 |
| 30 cm barrel | 38.6 |

A 30 cm barrel holds more air than the plunger can push into it. The dart only keeps accelerating while the gauge pressure behind it is above 1.4 N / A_barrel = 10.9 kPa (about 0.1 atm). Boyle's law puts that crossing at 24.7 cm with the measured geometry, sealed and isothermal. That is the ceiling. Sweeping the spring from 500 to 2400 N/m moves the peak from 15 to 25 cm and makes the speeds absurd. The spring was the wrong knob.

## What was tested and ruled out

**Taped joints.** `ia_model.Blaster` now takes `joints=(...)` and `joint_leak_diameter`. Each joint the dart has passed leaks to the atmosphere. Fitting stroke, spring and hole diameter together, the best fit picks a hole of 0.0 mm. Reason: the 30 cm barrel has a joint and is the highest point. A leak at a joint can only lower 30 cm. It cannot lift it above 22.5 cm. Joints might explain the drop at 45 cm; they cannot explain the peak.

**Stiffer spring.** Peak stays under 25 cm. Speed goes to 100 m/s.

**Less friction, adiabatic air.** Less friction moves the ceiling to ~25 cm. Adiabatic expansion cools the gas, so the pressure falls faster and the ceiling moves earlier, not later.

## What is left

Three things, and the first two are tangled.

1. **The stroke.** Every extra centimetre of stroke moves the peak about 4 cm down the barrel with the same spring. A 7 cm stroke puts the peak near 28 cm. The IA measured 5.0 cm.
2. **The chronograph on short barrels.** The data step from 22.5 to 30 cm is +19 m/s; the step before it was +1. No gas model does that. The calibrated model is 11–13 m/s high on all three short barrels and 10 m/s low at 30 cm. The IA put the muzzle against the chronograph. On a short barrel the dart leaves with pressure still behind it, and the puff of air ahead of the dart can trip the first sensor early, which reads low. At 30 cm the gauge pressure is about zero at exit, so the reading is clean. That matches the sign of every residual.

3. **Where the dart starts.** `Blaster(dart_start=...)` lets the loaded dart sit part way into the barrel, so it travels L − d. With the measured 5 cm stroke and the spring refit, d = 3 cm brings the error from 9.6 to 8.0 m/s and the 7.5 cm barrel from 48 to 37 m/s, the measured value. The peak only moves from 19 to 22 cm, and the 46 → 65 jump is still not there. Past 4 cm the 7.5 cm barrel starves. Starting the dart with less force than friction changes nothing; 1.4 N is about 11 kPa, which the plunger passes almost at once. Holding the dart back makes the fit worse and moves the peak toward the breech.

If the stroke is really longer than 5 cm, the model peak moves toward 30. If the short barrels were under-read, the measured peak moves toward 23. Both could be true. Neither is a fit.

## Measure, in this order

1. **Stroke and bore.** Prime the blaster, measure how far the plunger rod travels. Measure the plunger tube inside diameter, or fill it with water and read the volume. Put the numbers into `Blaster(stroke=..., r_plunger=...)` and rerun the script.
2. **Dart start.** Load a dart and measure how far its back sits inside the barrel, or how far the barrel overlaps the mount. Put it into `Blaster(dart_start=...)`.
3. **Chronograph distance.** Set it 20–30 cm from the muzzle. Shoot 22.5 cm and 30 cm alternately, five each. If 22.5 cm comes up to ~55 m/s, the short barrels were under-read.
4. **Joints, last.** Build 30 cm as 15 + 15 and compare with 22.5 + 7.5.

Do steps 1 and 2 before any refit. A spring fitted to a wrong stroke hides the real problem.

## The one-line check you can do without the code

Plunger volume versus barrel volume. If the barrel holds more air than the plunger sweeps, the dart cannot still be accelerating there. That is a volume ratio, and it is the whole answer to "why can't the spring fix it."
