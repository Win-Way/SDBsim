# SpringerDartBlasterSim
Springer Dart Blaster Simulator

All models are wrong. Some models are useful.

This project simulates a typical springer dart blaster, where a compressed spring pushes on a plunger, forcing air into a barrel and propelling a foam dart forwards.
There are a lot of variables that affect the exit velocity of the dart. This simulator attempts to account for the most common variables, while simplifyhing the complexity of others.

This model is in a prototype state. It functions and results in realistic exit velocities, but has not been verified against real world experimental setups.
In it's current state, it is recommended to only use the model to compare relative performance between different blaster configurations. Do not trust that the absolute FPS is correct.

This model simulates two cylinders connected by a volume of "dead space" where the cylinders do not travel. This would be sufficient is the event took place slowly, however a significant limiting factor of dart blasters comes from flow through a small orifice.
The model used here is the isentropic model for compressible subsonic flow through an orifice: https://web.cecs.pdx.edu/~gerry/class/ME322/notes/pdf/compressibleMdot.pdf
 
The orifice is simply the smallest cross sectional area in the flow. Oftentimes this may be at the back of the barrel, in whcih case the dead volume of the barrel is 0. 

<img width="1802" height="611" alt="image" src="https://github.com/user-attachments/assets/7aef20bc-0439-41b9-a289-321d5e659c80" />

The model currently assumes that all air seals are perfect, and mass is conserved within the system.


The simulation results are shown using matplotlib, and the exit fps is printed to the console. The remaining plunger travel when the dart exits the barrel is also shown.

## Conference talk

`conference_talk.py` is a symposium video of the barrel-length study. The unmeasured spring is calibrated to the six chronograph means, the residual is shown, and a one-at-a-time sensitivity ranks friction, leak, and foam modulus at fixed mass.

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python conference_talk.py
```

The talk is written to `outputs/conference_talk.mp4`. `design_talk.py` adds the projectile-structure slides (a crushable nose, a thin tail, and the comparison against a solid cylinder and a uniform shell) and rebuilds that file. `ia_visualize.py` is the earlier exploratory animation of the same model.

## Constitutive study

`constitutive.py` gives each dart an axial compression curve and a skirt contact. Foam is an open-cell solid scaled by relative density. Its fresh drag is the measured 1.4 N. A prior hit leaves a permanent set and, past the skirt limit, a leak. `paper_study.py` compares that prediction with the six chronograph means without fitting the curve to them, and it reports shell buckling and the energy stored in the crush curve.

```bash
.venv/bin/python paper_study.py
```

The figure is `outputs/paper_constitutive.png`. The write-up of the solver, the questions, the numbers, and the next measurement is `docs/simulation.md`. The same study as a note, with hypothesis, models, results, and the next measurement, is `docs/launcher_study.pdf` and `docs/launcher_study.docx`.

## Deformation page

`dart_ui.py` serves a page with one pair of sliders per material. Every material that is switched on is drawn together on the right: an animation of the shot, and speed against distance.

```bash
.venv/bin/python dart_ui.py
```

Open `http://127.0.0.1:8765`.
 
<img width="800" height="921" alt="image" src="https://github.com/user-attachments/assets/b468b317-f38e-4938-9238-24627486b7cb" />

Peak position
-------------
`peak_position.py` walks through why the calibrated model peaks at 19 cm when the chronograph peaks at 30 cm: the air budget (plunger swept volume versus barrel volume), a spring sweep that cannot move the peak, a stroke sweep that can, a test of the taped-joint idea that rules it out, and the residual pattern that points at the chronograph on short barrels. `docs/peak_position.md` is the written version and the measurement order.

```bash
.venv/bin/python peak_position.py
```

Inside the Shot (3D page)
-------------------------
`docs/launcher/` is a three.js page that fires the IA formula and the simulation side by side, with the air coloured by pressure, Max's six barrel lengths, and sliders for plunger stroke and dart start. Live at https://win-way.github.io/SDBsim/launcher/. `docs/launcher/model.js` is a JavaScript port of `ia_model.simulate`; check it against the Python with:

```bash
node docs/launcher/model.test.mjs
```
