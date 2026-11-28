# How the launcher simulation works

This note is the record of the study built on Fan Jiyun's Physics IA. The launcher is a spring-driven plunger that pushes air through a connecting tube into a barrel and out behind a dart. The code integrates that motion in time. It does not look up an exit speed.

Two dart models sit on the same gas solver. The calibrated study in `ia_model.py` treats distortion as a spring, a friction multiplier, and a leak diameter. The constitutive study in `constitutive.py` replaces those three knobs with a compression curve and a skirt contact. The chronograph is a test of both. Only the spring rate is fitted to it.

The numbers below are the ones the current scripts print. Geometry, the 1.4 N foam drag, and the six speeds are measurements. Solid moduli, elastomer and polymer drags, skirt dimensions, and the Gibson–Ashby coefficients are stated assumptions.

## What the study is trying to answer

Four questions, in the order they were asked.

1. Why does a longer barrel stop raising exit speed, and then lower it?
2. How does a crushed dart lose speed, and how much of that loss is material rather than mass?
3. Can a rigid-polymer projectile be light, nose-forward, and soft enough at the tip that the shank does not arrive at a target?
4. Can the material part be written as a constitutive model that is not fitted to the chronograph, so the six speeds become a prediction?

The first two questions are answered by the gas model plus a phenomenological dart. The third is answered by a layout search that still uses that dart. The fourth replaces the dart and changes the structural conclusion.

## What was measured

From the IA apparatus:

| Quantity | Value |
| --- | --- |
| Plunger radius | 15 mm |
| Plunger stroke | 50 mm |
| Barrel radius | 6.4 mm |
| Dart mass | 1.00 g |
| Dart length used as the half-length in the IA sample | 36 mm |
| Kinetic friction of the foam dart | 1.4 N |
| Connecting-tube equivalent length \(L_0 = l_3 r_3^2 / r_2^2\) | 10.681 mm |
| Atmospheric pressure | 101325 Pa |

Chronograph means, with an uncertainty on the mean of ±4 m/s:

| Barrel (cm) | 7.5 | 15.0 | 22.5 | 30.0 | 37.5 | 45.0 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Speed (m/s) | 37 | 45 | 46 | 65 | 54 | 39 |

Barrels longer than 22.5 cm are taped joints. That joint is a candidate for the steep drop after 30 cm, and the model does not contain a joint.

Not in the IA, and therefore estimated: spring rate, preload, plunger mass, plunger friction, discharge coefficient, the split of \(L_0\) into a tube length and a radius, and any material modulus.

## How one shot is computed

`simulate` in `ia_model.py` steps two pistons and two gas volumes. The time step is \(5 \times 10^{-6}\) s. The integrator is semi-implicit Euler: acceleration is computed, velocity is updated, then position is updated with the new velocity. The orifice makes the mass equations stiff. A classical Runge–Kutta step needs a much smaller \(\Delta t\) to land on the same exit speed, so the simpler step is the one that is used.

### The two volumes

Both volumes start at atmospheric pressure and 294.15 K. Air is an ideal gas held at that temperature:

\[
p = \frac{m R T}{V}, \qquad R = 287~\mathrm{J/(kg\cdot K)}.
\]

The plunger volume shrinks as the plunger moves forward and never goes below a small dead volume, \(4 \times 10^{-7}~\mathrm{m}^3\):

\[
V_1 = (S - x_1) A_p + V_{\mathrm{dead}}.
\]

The barrel volume grows as the rear face of the dart moves. The connecting tube is always part of it:

\[
V_2 = x_2 A_b + V_{\mathrm{tube}}.
\]

\(x_2\) is the position of the rear face, because that face is what sets the air volume. Exit is the moment that face reaches the barrel length. The shot continues after the plunger has seated. The original prototype stopped when the plunger bottomed, which hides the deceleration that happens later in a long barrel.

The tube volume is the measured equivalent length split into an assumed 20 mm tube. The orifice area is the area of that tube.

### Flow through the orifice

Mass moves from the high-pressure side to the low-pressure side through an isentropic orifice, including choked flow. The discharge coefficient on the connecting tube is 0.85. The critical pressure ratio for \(\gamma = 1.4\) is

\[
\left(\frac{2}{\gamma+1}\right)^{\gamma/(\gamma-1)} \approx 0.528.
\]

Below that ratio the mass flux uses the choked factor. Above it the subsonic isentropic expression is used. The same function runs in both directions and the two rates are subtracted, so a pressure reversal sends air back toward the plunger. Blow-by around the dart, when a leak area exists, uses the same function with a discharge coefficient of 0.65 and downstream pressure equal to the atmosphere.

### The two masses

The plunger is pushed by the spring and held back by the gauge pressure on its face and by 0.6 N of friction:

\[
m_p \ddot x_1 = k(S + \delta - x_1) - (p_1 - p_{\mathrm{atm}}) A_p - F_{p}.
\]

The default spring is \(k = 800~\mathrm{N/m}\) with a preload \(\delta = 35~\mathrm{mm}\). Plunger mass is 15 g. When the plunger reaches the end of the stroke it stays there. Friction opposes velocity. At rest it only cancels the net force up to 0.6 N, so the plunger does not creep through a static balance.

The dart is pushed by the gauge pressure on the bore area and dragged by kinetic friction:

\[
m_d \ddot x_2 = (p_2 - p_{\mathrm{atm}}) A_b - \mathrm{sign}(v_2)\, F_d.
\]

Friction is allowed to decelerate the dart. The original prototype clamped dart acceleration at zero, which made a longer barrel free. Here the dart slows once the bore force falls below the drag. It is declared stalled only after it has moved 20 mm, its speed is below 0.05 m/s, and the pressure force no longer exceeds friction. A numerical twitch at the breech is not a stall.

### What the IA formula left out

The IA compressed the plunger all at once and then set \(v = \sqrt{\int a\, dx}\). The chain rule for a dart that is already moving is \(v\, dv = a\, dx\), so that formula is missing the factor \(1/2\) inside the square root. This solver never uses it. Both pistons obey Newton's second law while the plunger is still moving, and the orifice delays the pressure rise in the barrel relative to an instantaneous compression. That delay is why the simulated peak sits near 19 cm even though a sealed, instantaneous-compression estimate peaks closer to 25–27 cm.

## The barrel-length result

The unmeasured spring was chosen by least squares on \(k\) from 600 to 1600 N/m, with the other plunger estimates held at the values above. Rates of 200 and 400 N/m do not drive the dart out of all six barrels, so they are outside the fit. The selected launcher is the default `Blaster`.

At the six measured lengths the calibrated model gives approximately

| Barrel (cm) | 7.5 | 15.0 | 22.5 | 30.0 | 37.5 | 45.0 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Model (m/s) | 47.8 | 57.9 | 58.6 | 55.2 | 49.6 | 40.3 |

Root-mean-square error against the six means is 9.6 m/s. The continuous curve peaks near 58.9 m/s at 19.4 cm. Residuals (model minus data) are positive on the short barrels and negative at 30 cm (about −10 m/s) and 37.5 cm (about −4 m/s).

Stiffening the spring moves that peak only between about 17 and 23 cm. It does not move the peak to the measured 30 cm. The shape after the peak is the friction mechanism: once \((p_2 - p_{\mathrm{atm}}) A_b < 1.4~\mathrm{N}\), the dart decelerates, and a longer barrel gives drag more time. Net work done on the dart up to the peak equals its kinetic energy, both 1.74 J.

The 9.6 m/s error is large next to the ±4 m/s uncertainty. The model has the rise and the fall. It does not have the measured location of the maximum. The taped joints on the long barrels are the remaining mechanical suspect. They are not in the equations.

`conference_talk.py` is the symposium video of this result: calibration, residual, then the material sensitivity below. `design_talk.py` appends the structure slides. Those slides still use the constant-stress nose described later.

## First material model: three knobs at fixed mass

The barrel study uses the measured dart: 1 g, 1.4 N, no extra squash drag. A separate set of presets, `MATERIALS`, keeps the mass at 1 g and changes only how the dart distorts. This is deliberate. A heavier dart would slow down for a reason that has nothing to do with the polymer.

Under a bore force \(F\), the axial squash is

\[
\delta = \delta_0 + F/k,
\]

capped at 60% of the length. The dart is drawn fatter by \(1 + 2\delta/L\). Friction is the preset drag, grown by the gauge pressure and by that fattening:

\[
F_d = F_0 \left(1 + \alpha \frac{\Delta p}{p_{\mathrm{atm}}}\right) \left(1 + \frac{2\delta}{L}\right).
\]

A leak is an assigned diameter. It is not computed from the squash.

At 30 cm, with every preset still weighing 1 g:

| Preset | Axial \(k\) | Fresh drag | Exit speed |
| --- | ---: | ---: | ---: |
| Rigid stand-in | \(5 \times 10^6\) N/m | 0.50 N | 61 m/s |
| Elastomer stand-in | \(6 \times 10^4\) N/m | 0.85 N | 59 m/s |
| Pristine foam | \(2.5 \times 10^3\) N/m | 1.4 N | 52 m/s |
| Damaged foam | \(2.0 \times 10^3\) N/m, 4 mm preset, 2.2 mm leak | 1.75 N | 35 m/s |

Changing one input at a time around the pristine foam (52 m/s at 30 cm):

| Change | Change in exit speed |
| --- | ---: |
| Drag ×2 | −17 m/s |
| Leak diameter 2.5 mm | −8 m/s |
| Drag ×1/2 | +7 m/s |
| Orifice discharge 0.50 | −2 m/s |
| Modulus ×1/2 | −2 m/s |
| Modulus ×2 | +1 m/s |

Contact and leak dominate modulus. The 61 m/s rigid case is a 1 g dart with a low assigned drag. It is not a solid polymer. A polypropylene cylinder that fills this bore weighs about 4 g.

The damaged-foam preset shows the direction of a bad shot. Its drag, leak, and preset are independent assignments. Nothing in that preset says they came from one crush.

## The projectile layout, and the assumption it depended on

`projectile_design.py` asks for a projectile that is light, statically stable, and soft at the nose. The bore radius is the measured 6.4 mm. The body used for the layout is a 6.15 mm sliding radius. Speed still comes from the phenomenological solver: the rigid preset, with the design mass substituted and an assumed 0.70 N of drag, fired from a 30 cm barrel on the 800 N/m spring.

Stability is a static margin. For a constant-diameter body the center of pressure is at mid-length. The margin in calibers is \((x_{cp} - x_{cm}) / (2R)\), with \(x\) measured from the nose. The gate is 0.15 caliber. This is a mass-distribution check. It is not a six-degree-of-freedom flight.

The nose gate, in this file, is a constant crush stress. Soft foam at 140 kg/m³ is given 0.20 MPa. Firm foam at 400 kg/m³ is given 1.10 MPa. Capacity has to be at least 1.25 times the muzzle kinetic energy. A long soft cap fails that layout because light material ahead of the center of pressure moves the center of mass backward.

The lightest layout that passes both gates is a graded nose and a short thin tail:

- 5 mm soft skin, 16 mm firm foam, 1.0 mm polypropylene bulkhead, 12 mm tail with a 0.45 mm wall, 1.8 mm skirt
- mass 1.14 g, length 35.8 mm
- exit speed about 55 m/s, kinetic energy 1.72 J
- constant-stress crush capacity 2.21 J
- static margin 0.19 caliber (center of mass 15.6 mm from the nose, center of pressure at 17.9 mm)
- tip force about 24 N, then about 131 N once the firm layer is crushing

Two references fail the gates. A solid polymer cylinder of this length weighs 3.85 g, leaves at about 22 m/s, has zero margin, and presents a hard face of several kilonewtons. A uniform light shell (4 mm soft cap, 26 mm tail, 0.4 mm wall) weighs 0.51 g and leaves at about 85 m/s, but its crush capacity is 0.10 J against a need of about 2.3 J, and its margin is 0.13 caliber.

The tail itself is not the problem. Classical axial buckling of a thin cylinder is

\[
\sigma_{cr} = \frac{E t}{r \sqrt{3(1-\nu^2)}}.
\]

For polypropylene at 1.4 GPa, a 0.45 mm wall, a 6.15 mm radius, and \(\nu = 0.40\), that stress is about 65 MPa. A factor of 0.3, the usual first knockdown for an imperfect shell, leaves about 19 MPa. A 20 N launch load puts about 1.2 MPa on the wall. The formula is not applied to a solid cylinder.

The 2.21 J capacity is only as good as the 1.10 MPa crush stress that was assigned to the 400 kg/m³ foam. The constitutive curve does not support that stress at that density. The conference slides still quote 2.21 J. The paper figure does not.

## The constitutive dart

`constitutive.py` is not fitted to the six speeds. When a `Dart` carries a `Solid`, the spring, the expansion factor, and the leak diameter are ignored. Each time step does this instead.

1. The bore force is \(F = (p_2 - p_{\mathrm{atm}}) A_b\).
2. Strain is the smallest strain at which the reload curve carries \(F/A\). Strain may rise by at most 0.004 in one step, and it is capped at 0.92. The cap keeps a flat plateau from jumping to densification in a single quasi-static step.
3. Compression is strain times length. It is what the animation draws.
4. The skirt uses the permanent set of the highest strain so far, plus the axial stress while the land still touches the bore.
5. The strain rate for the next step is \(\Delta \varepsilon / \Delta t\).

A prior hit is a slow crush applied and released before the shot. `constitutive_dart(solid, hit_force)` stores the strain at that force as `prior_strain`. On reload the dart carries nothing until strain passes the permanent set, then climbs the elastic slope up to the old peak, then rejoins the backbone:

\[
\varepsilon_p = \varepsilon_{\mathrm{peak}} - \sigma_{qs}(\varepsilon_{\mathrm{peak}}) / E.
\]

### Foam

The foam density is the measured 1 g divided by the bore volume of a 36 mm dart, about 216 kg/m³. The parent solid is a representative flexible polyurethane: 1200 kg/m³, 45 MPa, compressive strength 6 MPa. Relative density is \(\varphi \approx 0.18\).

Open-cell Gibson–Ashby scaling then gives

\[
E = E_s \varphi^2 \approx 1.46~\mathrm{MPa},
\]
\[
\sigma_{pl} = 0.3\, \sigma_{ys}\, \varphi^{1.5} \approx 0.14~\mathrm{MPa},
\]
\[
\varepsilon_d = \max(0.45,\ 1 - 1.4\varphi) \approx 0.75.
\]

The plateau is given a relative slope of 0.25 so each stress maps to one strain. Past densification the stress rises toward the solid modulus. The yield force on this bore is about 18 N. A 10 N hit is still elastic and leaves no set. A 25 N hit crosses the plateau.

Foam stress is multiplied by a rate factor \(1 + (\dot\varepsilon / 30)^{0.30}\). The reference rate and the exponent are a literature order of magnitude. They are not a fit, and they are applied only to foam.

### Skirt

The land is an assumed 0.8 mm thick and 8 mm long. Fresh foam drag is the measured 1.4 N. With an assumed friction coefficient of 0.35, that drag identifies a preload contact pressure. Retention of the land falls linearly with permanent strain and reaches zero at 12% set:

\[
\mathrm{retain} = 1 - \varepsilon_p / 0.12.
\]

While the land still touches, friction is \(\mu\) times the contact area times the pressure. The pressure is the preload scaled by retention, plus the confined Poisson pressure \(\nu/(1-\nu)\,\sigma\) from the axial stress. Foam's Poisson ratio is 0.05, so this addition is small. Once retention is negative, drag is zero and a gap opens. The gap is one skirt thickness at most, so the leak area cannot exceed the annulus of that thickness. The equivalent diameter of a fully opened skirt is 6.4 mm.

### Elastomer and polymer

Both are solid cylinders filling the bore. Their masses follow density.

| Solid | Density | Mass | Modulus | Yield | Poisson | Fresh drag |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Elastomer | 1100 kg/m³ | 5.10 g | 17 MPa | 8 MPa | 0.49 | 0.85 N, assumed |
| Polypropylene | 900 kg/m³ | 4.17 g | 1.4 GPa | 30 MPa | 0.40 | 0.50 N, assumed |

The elastomer is nearly incompressible. The factor \(\nu/(1-\nu)\) is about 1, so bore pressure is converted into wall pressure and then into drag. On this launcher that plug does not leave the barrel. The polymer is stiff on the scale of the bore pressure. Its yield, 30 MPa, is far above the 1 MPa scale of the foam curve. It leaves slowly because it is heavy, at about 19 m/s from a 30 cm barrel.

## What the constitutive model predicts

`paper_study.py` fires one long shot and reads the speed at each of the six lengths. Fresh foam, with no hit:

| Barrel (cm) | 7.5 | 15.0 | 22.5 | 30.0 | 37.5 | 45.0 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Data (m/s) | 37 | 45 | 46 | 65 | 54 | 39 |
| Calibrated spring model | 47.8 | 57.9 | 58.6 | 55.2 | 49.6 | 40.3 |
| Fresh foam column | 47.2 | 56.8 | 57.1 | 53.6 | 47.7 | 37.9 |

The foam column was not adjusted to these speeds. Its root-mean-square error is 9.5 m/s, next to 9.6 m/s for the calibrated spring model. It sits slightly below the spring model because the skirt adds a little Poisson drag while the column is loaded. The same residual remains: both predictions are high on the short barrels and low at 30 cm. An unfitted foam dart with the measured drag is already as close as the fitted launcher. Fitting the foam constants to the same six points would tighten the table and remove the test.

A 25 N hit, released before the shot, drives a peak strain of 0.754 and a permanent set of 0.620. Skirt drag falls to zero and the equivalent leak is 6.40 mm. Speeds along the barrel are approximately

| Barrel (cm) | 7.5 | 15.0 | 22.5 | 30.0 | 37.5 | 45.0 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Foam after 25 N | 29.9 | 25.1 | 19.8 | 15.1 | 11.5 | 8.9 |

The crushed dart still exits a 45 cm barrel. An earlier uncapped gap, about 13 mm of equivalent diameter, stalled it. The cap at one skirt thickness is what lets it leave. Exit speed falls along the whole barrel because the seal is already gone at the breech.

The figure is `outputs/paper_constitutive.png`. The left panel is the axial curve, with a dashed unload after the 25 N hit. The middle panel is the chronograph against both predictions and the crushed dart. The right panel is skirt drag falling from 1.4 N to zero by 12% permanent strain, and the leak rising toward 6.4 mm.

### What this does to the nose

Energy on the foam curve is \(\int \sigma\, d\varepsilon\) times the bore area times the layer length. For a 16 mm layer:

| Foam | Energy to densification |
| --- | ---: |
| 140 kg/m³ skin | 0.13 J |
| 400 kg/m³ core | 0.40 J |

Muzzle energy of the light graded dart is about 1.7 J. A nose built from these layers does not finish the impact. The constant-stress design stored 2.21 J only because it assigned 1.10 MPa to a foam whose Gibson–Ashby plateau is a few tenths of a megapascal. That overstatement is a result. The slides that still say 2.2 J should not be cited as this curve.

The practical tension is specific energy. Raising crush stress at fixed density stores more energy per gram and raises the force the target feels. Adding length at low density stores energy by adding mass in front of the center of pressure and pulls the margin the wrong way. A solid elastomer nose long enough to store about 2 J weighed about 4.5 g and left at about 21 m/s in the earlier estimate, and a solid plug of this bore does not launch at all once Poisson contact is included.

The page at `http://127.0.0.1:8765` (`dart_ui.py`) is the same constitutive shot with one prior-hit slider per solid, from 0 to 40 N. The animation, the stress–strain curve, and the speed-distance curve update together. Polymer yield is off the 1 MPa axis on purpose.

## What is measured, and what is assumed

Measured, and used as measurements:

- plunger and barrel geometry, dart mass, dart length, 1.4 N foam drag
- the six chronograph means and the ±4 m/s uncertainty on the mean
- the connecting-tube equivalent length

Calibrated, and labeled as calibrated:

- spring rate 800 N/m, with preload, plunger mass, plunger friction, discharge coefficient, and plunger dead volume held at the estimates above

Assumed, and not to be quoted as data:

- flexible-PU parent modulus and strength, the Gibson–Ashby coefficients 0.3 and 1.4, the 0.25 plateau slope
- elastomer and polymer density, modulus, yield, Poisson ratio, and fresh drag
- skirt thickness, skirt length, friction coefficients, and the 12% strain at which the land loses the bore
- the rate factor
- the 0.3 buckling knockdown
- the constant crush stresses in `projectile_design.py`
- the isothermal bore and the absence of a taped joint

## Where the code lives

| File | Role |
| --- | --- |
| `ia_model.py` | Gas solver, calibrated blaster, phenomenological presets, constitutive hook |
| `constitutive.py` | Compression curve, skirt, buckling stress |
| `paper_study.py` | Chronograph comparison, crushed-dart prediction, nose energy, `outputs/paper_constitutive.png` |
| `projectile_design.py` | Layout search under the constant-stress nose |
| `conference_talk.py`, `design_talk.py` | Symposium video. Structure slides still use the 2.21 J nose |
| `dart_ui.py`, `ui/index.html` | Prior-hit page for the three solids |
| `SpringerBlasterSim.py`, `SmileySim.py` | Original prototypes. Friction cannot slow the dart, and the run stops when the plunger seats |

Run the paper comparison with the project environment:

```bash
MPLCONFIGDIR=/tmp/mpl .venv/bin/python paper_study.py
```

## Next step

The prediction that has not been tested is the crushed dart. Crush a foam dart quasi-statically to 25 N, release it, measure the permanent set and whether the skirt still seals, then chronograph it at the same six lengths. The model says the speed should fall along the barrel from about 30 m/s to about 9 m/s, with no skirt drag and a leak on the order of the skirt thickness. Agreement would support the skirt rule. A dart that still seals, or that stalls, would falsify the 12% land limit or the gap cap.

Before that shot is worth a fitted curve, measure the curve itself. A compression test on this foam, up through densification and back, replaces the representative 45 MPa and 6 MPa parent and the assumed plateau slope. A second test at a higher rate checks whether \(1 + (\dot\varepsilon/30)^{0.30}\) is the right order. Skirt thickness, land length, and a friction coefficient measured on the barrel replace the assumed land. Those measurements stay out of the chronograph fit. The six speeds remain the test.

The launcher residual is a separate experiment. High-speed positions of the plunger and the dart would show whether 800 N/m and the orifice lag are right, and whether the 30 cm peak appears only when the barrel contains the taped joint. An isothermal bore is a modeling choice. Repeating the fresh-foam prediction with an adiabatic plunger volume is a sensitivity, and it should be reported as one.

The nose has to be redesigned from the measured curve, or from the Gibson–Ashby curve if the compression test is still pending. The design constraint is unchanged: crush capacity at least 1.25 times muzzle kinetic energy, static margin at least 0.15 caliber, and a soft face. On the present curve a 16 mm layer at 400 kg/m³ stores 0.40 J, so the 5 mm plus 16 mm graded nose does not meet the energy gate. The conference slides should be rebuilt only after that redesign, and they should stop quoting 2.21 J.

A hollow elastomer skirt is a different solid from the plug that fails to launch. It needs its own wall thickness, its own measured drag, and its own confined-compression response. Static margin still needs a flight check if the claim is that the dart does not tumble. A margin of 0.19 caliber only says the center of mass is ahead of mid-length.
