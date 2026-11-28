"""Structural design of a light, stable, soft-nosed polymer projectile.

The bore is the measured 6.4 mm radius. A solid polymer filling that bore is
several times heavier than the 1 g foam dart, so it leaves more slowly. A
uniformly light shell puts the center of mass on the center of pressure and
tumbles. The nose also has to be long enough that the rigid shank never
reaches the target.

Representative material values, not measurements on this launcher:
  polypropylene shell, 900 kg/m3, yield 30 MPa, wall 0.45 mm
  soft foam skin, 140 kg/m3, crush stress 0.20 MPa
  firm crushable foam, 400 kg/m3, crush stress 1.10 MPa
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace

from constitutive import polymer, shell_buckling
from ia_model import MATERIALS, Blaster, simulate

R_BORE = 0.0064
R = 0.00615  # sliding fit inside the 6.4 mm bore
AREA = math.pi * R ** 2
RHO_PP = 900.0
RHO_SOFT = 140.0       # open-cell foam, crushes first
RHO_FIRM = 400.0       # denser crushable foam, still not a rigid core
SIGMA_SOFT = 0.20e6
SIGMA_FIRM = 1.10e6
SIGMA_YIELD = 30e6
WALL = 0.00045
BULKHEAD = 0.0010
SKIRT = 0.0018
SAFETY = 1.25
BARREL = 0.30


@dataclass(frozen=True)
class Design:
    name: str
    soft: float
    firm: float
    tail: float
    wall: float
    bulk: float
    skirt: float
    mass: float
    x_cm: float
    x_cp: float
    margin_cal: float
    crush_energy: float
    soft_force: float
    firm_force: float
    kinetic: float
    exit_speed: float
    bottoms_out: bool
    stable: bool

    @property
    def length(self) -> float:
        return self.soft + self.firm + self.bulk + self.tail + self.skirt

    @property
    def nose(self) -> float:
        return self.soft + self.firm


def _exit(mass: float) -> float:
    dart = replace(MATERIALS["rigid"], mass=mass, friction=0.70, name="designed")
    shot = simulate(Blaster(spring_k=800.0, dart=dart), barrel_length=BARREL, t_end=0.08)
    return shot.exit_speed if shot.exited else 0.0


def _build(soft: float, firm: float, tail: float, wall: float, name: str = "", bulk: float = BULKHEAD) -> Design:
    """Positions are measured from the nose tip, aft positive."""
    soft_m = RHO_SOFT * AREA * soft
    firm_m = RHO_FIRM * AREA * firm
    bulk_m = RHO_PP * AREA * bulk
    r_in = max(R - wall, 0.0)
    tail_m = RHO_PP * math.pi * (R**2 - r_in**2) * tail
    skirt_m = RHO_SOFT * math.pi * (R**2 - (R - 0.0008) ** 2) * SKIRT
    mass = soft_m + firm_m + bulk_m + tail_m + skirt_m
    x_soft = soft / 2
    x_firm = soft + firm / 2
    x_bulk = soft + firm + bulk / 2
    x_tail = soft + firm + bulk + tail / 2
    x_skirt = soft + firm + bulk + tail + SKIRT / 2
    x_cm = (
        soft_m * x_soft + firm_m * x_firm + bulk_m * x_bulk + tail_m * x_tail + skirt_m * x_skirt
    ) / mass
    length = soft + firm + bulk + tail + SKIRT
    x_cp = length / 2
    margin = (x_cp - x_cm) / (2 * R)
    soft_force = SIGMA_SOFT * AREA
    firm_force = SIGMA_FIRM * AREA
    crush_energy = soft_force * soft + firm_force * firm
    speed = _exit(mass)
    kinetic = 0.5 * mass * speed**2
    return Design(
        name=name,
        soft=soft,
        firm=firm,
        tail=tail,
        wall=wall,
        bulk=bulk,
        skirt=SKIRT,
        mass=mass,
        x_cm=x_cm,
        x_cp=x_cp,
        margin_cal=margin,
        crush_energy=crush_energy,
        soft_force=soft_force,
        firm_force=firm_force,
        kinetic=kinetic,
        exit_speed=speed,
        bottoms_out=crush_energy < SAFETY * kinetic,
        stable=margin >= 0.15,
    )


def solid_reference() -> Design:
    """Solid polypropylene, no crushable nose. Heavy, neutral stability, hard face."""
    length = 0.036
    mass = RHO_PP * AREA * length
    speed = _exit(mass)
    kinetic = 0.5 * mass * speed**2
    return Design(
        name="Solid polymer",
        soft=0.0,
        firm=0.0,
        tail=length,
        wall=R,
        bulk=0.0,
        skirt=0.0,
        mass=mass,
        x_cm=length / 2,
        x_cp=length / 2,
        margin_cal=0.0,
        crush_energy=0.0,
        soft_force=SIGMA_YIELD * AREA,
        firm_force=SIGMA_YIELD * AREA,
        kinetic=kinetic,
        exit_speed=speed,
        bottoms_out=True,
        stable=False,
    )


def uniform_shell() -> Design:
    """Light shell and a 4 mm soft cap. Fast, but the cap cannot absorb the impact."""
    # A thin closure, not a forward mass. The 4 mm cap is cosmetic.
    return _build(0.004, 0.0, 0.026, WALL, name="Uniform light shell", bulk=0.0004)


def select() -> Design:
    """Lightest build that stays stable and does not let the rigid shank arrive."""
    best = None
    # The crushable mass has to sit in front of mid-length. A long low-density
    # cap puts that mass behind the center of pressure, so the soft layer stays short.
    for soft in (0.003, 0.005):
        for firm in (0.014, 0.016, 0.018, 0.020, 0.024):
            for tail in (0.008, 0.012, 0.016):
                design = _build(soft, firm, tail, WALL)
                if design.bottoms_out or not design.stable:
                    continue
                if best is None or design.mass < best.mass:
                    best = design
    if best is None:
        raise RuntimeError("no design met the crush and stability limits")
    return _build(best.soft, best.firm, best.tail, best.wall, name="Graded nose, light tail", bulk=best.bulk)


def launch_stress(design: Design) -> float:
    """Axial stress in the shell at the 20 N peak bore force from the calibrated shot."""
    r_in = R - design.wall
    if r_in <= 0:
        area = math.pi * R**2
    else:
        area = math.pi * (R**2 - r_in**2)
    return 20.0 / area


def concepts() -> list[Design]:
    return [solid_reference(), uniform_shell(), select()]


def main():
    rows = concepts()
    for d in rows:
        if d.wall < 0.5 * R:
            buck = shell_buckling(polymer().modulus, d.wall, R, polymer().poisson)[1] / 1e6
            buck_text = f"{buck:4.1f} MPa"
        else:
            buck_text = "n/a"
        print(
            f"{d.name:24} m={d.mass*1000:5.2f} g  L={d.length*1000:5.1f} mm  "
            f"soft={d.soft*1000:4.0f} firm={d.firm*1000:4.0f} tail={d.tail*1000:4.0f}  "
            f"v={d.exit_speed:4.0f}  KE={d.kinetic:4.2f} J  crush={d.crush_energy:4.2f} J  "
            f"margin={d.margin_cal:4.2f} cal  Fsoft={d.soft_force:4.0f} N  "
            f"stable={d.stable} bottoms={d.bottoms_out}  "
            f"shell={launch_stress(d)/1e6:4.2f} MPa  buckling={buck_text}"
        )


if __name__ == "__main__":
    main()
