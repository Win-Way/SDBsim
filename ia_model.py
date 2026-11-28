"""Springer simulation tuned to Fan Jiyun's Physics IA apparatus.

Measured values come from the IA (plunger and barrel geometry, dart mass,
kinetic friction, and the connecting-tube constant used in the sample
calculation). Spring rate, preload, plunger mass, and the split of the
tube into a length and a radius are not in the IA; they are estimates
chosen so a finite-time plunger stroke reproduces the measured shape:
exit speed rises up to about 30 cm of barrel, then falls.

The IA treated the plunger as compressing instantly and set v = sqrt(integral a dx).
This model integrates Newton's second law while the plunger is still moving,
which is the correction described in the IA evaluation. Once the dart is
moving, kinetic friction keeps opposing the velocity, so the dart can slow
down after the pressure force drops below friction. That is the mechanism
behind an optimal barrel length.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace

import numpy as np

R_AIR = 287.0
GAMMA = 1.4
CRIT_RATIO = (2.0 / (GAMMA + 1.0)) ** (GAMMA / (GAMMA - 1.0))
CHOKE_FACTOR = (2.0 / (GAMMA + 1.0)) ** ((GAMMA + 1.0) / (2.0 * (GAMMA - 1.0)))


@dataclass(frozen=True)
class Dart:
    """Foam dart, or a stand-in material with the same mass.

    `friction` is the kinetic friction measured by dragging the dart (IA: 1.4 N).
    `expansion` is how much that friction grows when gauge pressure inflates a
    soft dart against the barrel. `leak_diameter` is an equivalent blow-by hole;
    a distorted dart seals worse. `stiffness` is the axial spring of the foam,
    used to draw the squash and to raise drag as the dart fattens.
    """

    name: str = "Foam (IA dart)"
    mass: float = 0.001
    length: float = 0.036
    friction: float = 1.4
    expansion: float = 0.0
    leak_diameter: float = 0.0
    stiffness: float = 1.0e7
    # Permanent squash already in the foam before the shot, in metres.
    preset_compression: float = 0.0
    color: str = "#e07a3d"
    # When set, axial stress and skirt contact come from constitutive.py.
    # The spring, expansion, and leak diameter above are then unused.
    solid: object | None = None
    prior_strain: float = 0.0


# Mass is held at the IA value so material differences are distortion and
# friction, not a heavier projectile.
# The barrel-length model uses the friction measured in the IA, 1.4 N, and does
# not add extra drag from squash. Material presets below are estimates: the IA
# did not measure Young's modulus or blow-by.
IA_DART = Dart(name="IA foam dart", friction=1.4, stiffness=1.0e7, color="#e09f3e")

MATERIALS = {
    "rigid": Dart(
        name="Rigid plastic",
        friction=0.50,
        expansion=0.0,
        leak_diameter=0.0,
        stiffness=5.0e6,
        color="#3d5a80",
    ),
    "rubber": Dart(
        name="Rubber",
        friction=0.85,
        expansion=0.12,
        leak_diameter=0.0,
        stiffness=6.0e4,
        color="#2a9d8f",
    ),
    "foam": Dart(
        name="Pristine foam",
        friction=1.4,
        expansion=0.20,
        leak_diameter=0.0,
        stiffness=2.5e3,
        color="#e09f3e",
    ),
    "distorted": Dart(
        name="Distorted foam",
        friction=1.75,
        expansion=0.30,
        leak_diameter=0.0022,
        stiffness=2.0e3,
        preset_compression=0.004,
        color="#bb3e03",
    ),
}


@dataclass(frozen=True)
class Blaster:
    """IA apparatus plus the few plunger-spring values the IA did not measure."""

    # Measured. Plunger radius 1.5 cm, stroke 5.0 cm, barrel radius 0.64 cm.
    r_plunger: float = 0.015
    stroke: float = 0.050
    r_barrel: float = 0.0064
    # Connecting tube written as an equivalent barrel length in the sample calc:
    # l3 * r3^2 / r2^2 = 0.010681 m. Split below assumes a 2 cm tube.
    dead_length_equiv: float = 0.010681
    tube_length: float = 0.020
    # Estimated so the plunger finishes on a similar timescale to the dart.
    plunger_mass: float = 0.015
    spring_k: float = 800.0
    preload: float = 0.035
    plunger_friction: float = 0.6
    discharge: float = 0.85
    # Small volume that remains in front of the plunger at the end of the stroke.
    plunger_dead: float = 4.0e-7
    temperature: float = 294.15
    patm: float = 101325.0
    dart: Dart = IA_DART
    # Taped joints, as distances from the breech. Once the dart's rear face
    # passes a joint, that joint can leak to the atmosphere through a hole of
    # `joint_leak_diameter`. Both default to "no joints".
    joints: tuple = ()
    joint_leak_diameter: float = 0.0
    # How far into the barrel the dart's rear face already sits when loaded
    # (barrel overlapping the mount or nozzle). The dart travels L - dart_start.
    dart_start: float = 0.0

    @property
    def swept_volume(self) -> float:
        """Air the plunger pushes out over the full stroke."""
        return self.stroke * self.area_plunger

    @property
    def area_plunger(self) -> float:
        return math.pi * self.r_plunger**2

    @property
    def area_barrel(self) -> float:
        return math.pi * self.r_barrel**2

    @property
    def tube_radius(self) -> float:
        # l3 * r3^2 = dead_length_equiv * r_barrel^2
        return math.sqrt(self.dead_length_equiv * self.r_barrel**2 / self.tube_length)

    @property
    def area_orifice(self) -> float:
        return math.pi * self.tube_radius**2

    @property
    def tube_volume(self) -> float:
        return self.area_orifice * self.tube_length


def _flow(p_up: float, p_down: float, area: float, discharge: float, temperature: float) -> float:
    """Isentropic mass flow through an orifice, including choked flow."""
    if area <= 0.0 or p_up <= p_down or p_up <= 1.0:
        return 0.0
    ratio = max(p_down, 1.0) / p_up
    scale = discharge * area * p_up * math.sqrt(GAMMA / (R_AIR * temperature))
    if ratio <= CRIT_RATIO:
        return scale * CHOKE_FACTOR
    term = (2.0 / (GAMMA - 1.0)) * (
        ratio ** (2.0 / GAMMA) - ratio ** ((GAMMA + 1.0) / GAMMA)
    )
    if term <= 0.0:
        return 0.0
    return scale * math.sqrt(term)


def _pressure(mass: float, volume: float, temperature: float) -> float:
    if volume <= 1e-12 or mass <= 0.0:
        return 0.0
    return mass * R_AIR * temperature / volume


@dataclass
class Shot:
    t: np.ndarray
    x_plunger: np.ndarray
    v_plunger: np.ndarray
    x_dart: np.ndarray
    v_dart: np.ndarray
    p_plunger: np.ndarray
    p_barrel: np.ndarray
    compression: np.ndarray
    friction: np.ndarray
    exited: bool
    exit_speed: float
    exit_time: float

    def at(self, time: float) -> dict:
        i = int(np.clip(np.searchsorted(self.t, time), 0, len(self.t) - 1))
        return {
            "t": float(self.t[i]),
            "x_plunger": float(self.x_plunger[i]),
            "v_plunger": float(self.v_plunger[i]),
            "x_dart": float(self.x_dart[i]),
            "v_dart": float(self.v_dart[i]),
            "p_plunger": float(self.p_plunger[i]),
            "p_barrel": float(self.p_barrel[i]),
            "compression": float(self.compression[i]),
            "friction": float(self.friction[i]),
        }


def simulate(
    blaster: Blaster = Blaster(),
    barrel_length: float = 0.60,
    dt: float = 5e-6,
    t_end: float = 0.08,
) -> Shot:
    """Fire once. `x_dart` is the rear face, which is what sets the air volume.

    The run continues after the plunger seats. It stops when the rear face
    clears `barrel_length` (the seal breaks) or the dart has stopped.
    """
    b = blaster
    dart = b.dart
    ap, ab = b.area_plunger, b.area_barrel
    leak_area = math.pi * (dart.leak_diameter / 2.0) ** 2
    prev_strain = dart.solid.permanent_strain(dart.prior_strain) if dart.solid is not None else 0.0
    strain_rate = 0.0

    v1_0 = b.stroke * ap + b.plunger_dead
    m1 = b.patm * v1_0 / (R_AIR * b.temperature)
    m2 = b.patm * b.tube_volume / (R_AIR * b.temperature)

    x1 = 0.0
    v1 = 0.0
    x2 = 0.0
    v2 = 0.0

    n = int(t_end / dt) + 1
    t = np.empty(n)
    xp = np.empty(n)
    vp = np.empty(n)
    xd = np.empty(n)
    vd = np.empty(n)
    p1s = np.empty(n)
    p2s = np.empty(n)
    comps = np.empty(n)
    frics = np.empty(n)

    exited = False
    exit_speed = 0.0
    exit_time = t_end
    steps = 0

    for i in range(n):
        vol1 = max((b.stroke - x1) * ap + b.plunger_dead, 1e-12)
        vol2 = max(x2 * ab + b.tube_volume, 1e-12)
        p1 = _pressure(m1, vol1, b.temperature)
        p2 = _pressure(m2, vol2, b.temperature)
        gauge = p2 - b.patm
        pressure_force = gauge * ab

        if dart.solid is not None:
            solid = dart.solid
            ceiling = min(0.92, prev_strain + 0.004)
            strain = solid.strain_for_force(
                max(pressure_force, 0.0), dart.prior_strain, strain_rate, ceiling
            )
            compression = strain * solid.length
            # Skirt damage follows the permanent set, including further crush this shot.
            peak = max(dart.prior_strain, strain)
            stress = solid.carrying(strain, dart.prior_strain, strain_rate)
            friction, leak_area, _contact = solid.skirt(solid.permanent_strain(peak), stress)
            if i > 0:
                strain_rate = (strain - prev_strain) / dt
            prev_strain = strain
        else:
            # Phenomenological squash used by the calibrated barrel-length study.
            compression = dart.preset_compression
            if pressure_force > 0.0 and dart.stiffness > 0.0:
                compression = min(
                    dart.preset_compression + pressure_force / dart.stiffness,
                    0.6 * dart.length,
                )
            fatten = 1.0 + (2.0 * compression / dart.length if dart.length else 0.0)
            friction = dart.friction * (1.0 + dart.expansion * max(gauge, 0.0) / b.patm) * fatten

        t[i] = i * dt
        xp[i] = x1
        vp[i] = v1
        xd[i] = x2
        vd[i] = v2
        p1s[i] = p1
        p2s[i] = p2
        comps[i] = compression
        frics[i] = friction
        steps = i + 1

        if x2 >= barrel_length - b.dart_start and v2 >= 0.0:
            exited = True
            exit_speed = v2
            exit_time = i * dt
            break
        # Only after the dart has actually travelled. A tiny numerical creep
        # at the breech is not a stall.
        if x2 > 0.02 and abs(v2) < 0.05 and pressure_force <= friction:
            exit_speed = 0.0
            exit_time = i * dt
            break

        # Orifice between plunger and barrel, plus blow-by around a distorted dart.
        mdot = _flow(p1, p2, b.area_orifice, b.discharge, b.temperature)
        mdot -= _flow(p2, p1, b.area_orifice, b.discharge, b.temperature)
        # Joints the dart has already passed are open to the atmosphere.
        joints_behind = sum(1 for j in b.joints if x2 > j)
        joint_area = joints_behind * math.pi * (b.joint_leak_diameter / 2.0) ** 2
        total_leak_area = leak_area + joint_area
        leak = _flow(p2, b.patm, total_leak_area, 0.65, b.temperature)
        leak -= _flow(b.patm, p2, total_leak_area, 0.65, b.temperature)

        spring = b.spring_k * (b.stroke + b.preload - x1)
        seated = x1 >= b.stroke - 1e-6 and v1 >= 0.0
        if seated:
            a1 = 0.0
            v1 = 0.0
            x1 = b.stroke
        else:
            drag = b.plunger_friction * (1.0 if v1 > 1e-4 else -1.0 if v1 < -1e-4 else 0.0)
            if abs(v1) <= 1e-4:
                net = spring - (p1 - b.patm) * ap
                drag = math.copysign(min(abs(net), b.plunger_friction), net)
            a1 = (spring - (p1 - b.patm) * ap - drag) / b.plunger_mass

        # Kinetic friction opposes velocity and is allowed to decelerate the dart.
        # Static friction only holds it at rest.
        if abs(v2) <= 1e-3 and abs(pressure_force) <= friction:
            a2 = 0.0
            v2 = 0.0
        else:
            oppose = 1.0 if v2 >= 0.0 else -1.0
            a2 = (pressure_force - oppose * friction) / dart.mass

        # Semi-implicit Euler. The orifice makes the mass equations stiff enough
        # that classical RK4 needs a much smaller step for the same result.
        v1 = v1 + dt * a1
        x1 = x1 + dt * v1
        v2 = v2 + dt * a2
        x2 = x2 + dt * v2
        if x1 >= b.stroke:
            x1 = b.stroke
            if v1 > 0.0:
                v1 = 0.0
        if x1 < 0.0:
            x1 = 0.0
            if v1 < 0.0:
                v1 = 0.0
        if x2 < 0.0:
            x2 = 0.0
            v2 = 0.0

        m1 = max(m1 - mdot * dt, 1e-9)
        m2 = max(m2 + (mdot - leak) * dt, 1e-9)

    sl = slice(0, steps)
    return Shot(
        t=t[sl],
        x_plunger=xp[sl],
        v_plunger=vp[sl],
        x_dart=xd[sl],
        v_dart=vd[sl],
        p_plunger=p1s[sl],
        p_barrel=p2s[sl],
        compression=comps[sl],
        friction=frics[sl],
        exited=exited,
        exit_speed=exit_speed,
        exit_time=exit_time,
    )


def constitutive_dart(solid, hit_force: float = 0.0) -> Dart:
    """Dart whose stress and skirt contact come from `solid`.

    `hit_force` is a slow crush applied and released before the shot.
    """
    peak = 0.0
    if hit_force > 0.0:
        peak = solid.strain_for_force(hit_force, 0.0, 0.0, 0.92)
    return Dart(
        name=solid.name,
        mass=solid.mass,
        length=solid.length,
        color=solid.color,
        solid=solid,
        prior_strain=peak,
    )


def exit_speed(blaster: Blaster, barrel_length: float, **kwargs) -> float:
    shot = simulate(blaster, barrel_length=barrel_length, **kwargs)
    if shot.exited:
        return shot.exit_speed
    # Fell short of the muzzle.
    return float("nan")


# Processed means from the IA, Table 3. Uncertainty on the mean is ±4 m/s.
IA_BARREL_CM = np.array([7.50, 15.00, 22.50, 30.00, 37.50, 45.00])
IA_SPEED = np.array([37.0, 45.0, 46.0, 65.0, 54.0, 39.0])
IA_SPEED_UNCERTAINTY = 4.0


def sweep_exit_speed(
    blaster: Blaster,
    lengths: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    if lengths is None:
        lengths = np.linspace(0.04, 0.55, 27)
    speeds = np.array([exit_speed(blaster, L) for L in lengths])
    return lengths, speeds


if __name__ == "__main__":
    lengths = IA_BARREL_CM / 100.0
    shot = simulate(Blaster(), barrel_length=0.60)
    print("IA barrel length model")
    print(f"{'L cm':>8} {'sim m/s':>8} {'measured':>8}")
    for L, measured in zip(lengths, IA_SPEED):
        i = int(np.searchsorted(shot.x_dart, L))
        print(f"{L*100:8.1f} {shot.v_dart[i]:8.1f} {measured:8.0f}")
    print()
    print("Materials at 30 cm")
    for dart in MATERIALS.values():
        s = simulate(replace(Blaster(), dart=dart), barrel_length=0.30)
        print(
            f"{dart.name:16} {s.exit_speed:6.1f} m/s  "
            f"squash {s.compression.max()*1000:4.1f} mm  "
            f"peak friction {s.friction.max():4.1f} N"
        )
