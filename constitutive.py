"""Compression curve, skirt contact, and shell buckling for the dart.

The gas model is unchanged. What changes is the solid. A foam dart is an
open-cell cellular solid (Gibson–Ashby). Its axial curve has an elastic rise,
a plateau, and densification. A prior hit unloads along the elastic slope and
leaves a permanent set. The skirt seal is a separate contact: the fresh foam
drag of 1.4 N is the measured normal force, and crush reduces that contact
until a gap opens. Elastomer and polypropylene use the same contact form with
assumed fresh-drag targets. Their masses follow density, so a solid slug is
heavier than the 1 g foam dart.

Nothing in this file is adjusted to the chronograph.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

# Open-cell polyurethane. Solid properties are representative flexible-PU values.
# Foam density is the measured 1 g divided by the bore volume of a 36 mm dart.
R_BORE = 0.0064
DART_LENGTH = 0.036
BORE_AREA = math.pi * R_BORE ** 2
FOAM_DENSITY = 0.001 / (BORE_AREA * DART_LENGTH)
SOLID_PU_DENSITY = 1200.0
SOLID_PU_MODULUS = 45.0e6
SOLID_PU_STRENGTH = 6.0e6
GIBSON_C = 0.3

# Skirt land. Geometry is a design assumption. mu is a sliding coefficient.
SKIRT_THICKNESS = 0.0008
SKIRT_LENGTH = 0.008
MU_FOAM = 0.35
FOAM_DRAG = 1.4  # measured, IA drag test
# Permanent skirt strain at which the land drops below the bore.
SKIRT_SEAL_STRAIN = 0.12

# Rate hardening of the plateau. Literature order, not a fit.
RATE_REF = 30.0  # 1/s
RATE_EXPONENT = 0.30


@dataclass(frozen=True)
class Solid:
    """One dart material. `kind` selects the axial curve."""

    name: str
    kind: str
    density: float
    modulus: float
    strength: float
    poisson: float
    mu: float
    fresh_drag: float
    length: float = DART_LENGTH
    radius: float = R_BORE
    color: str = "#44403c"
    phi: float = 1.0
    densify: float = 0.75

    @property
    def mass(self) -> float:
        return self.density * BORE_AREA * self.length

    @property
    def young(self) -> float:
        if self.kind == "foam":
            return SOLID_PU_MODULUS * self.phi ** 2
        return self.modulus

    @property
    def plateau(self) -> float:
        if self.kind == "foam":
            return GIBSON_C * SOLID_PU_STRENGTH * self.phi ** 1.5
        return self.strength

    @property
    def yield_strain(self) -> float:
        young = self.young
        if young <= 0.0:
            return 0.0
        return self.plateau / young

    def stress_qs(self, strain: float) -> float:
        """Quasi-static compressive stress. Strain is positive in compression."""
        strain = min(max(strain, 0.0), 0.92)
        young = self.young
        ey = self.yield_strain
        if self.kind == "foam":
            if strain <= ey:
                return young * strain
            ed = self.densify
            span = max(ed - ey, 1e-6)
            # A small positive slope keeps a unique strain on the plateau.
            if strain <= ed:
                return self.plateau * (1.0 + 0.25 * (strain - ey) / span)
            extra = (strain - ed) / max(1.0 - ed, 0.05)
            return self.plateau * 1.25 + SOLID_PU_MODULUS * extra ** 2
        if strain <= ey:
            return young * strain
        return self.strength + 0.05 * young * (strain - ey)

    def rate_factor(self, strain_rate: float) -> float:
        if strain_rate <= 0.0 or self.kind != "foam":
            return 1.0
        return 1.0 + (strain_rate / RATE_REF) ** RATE_EXPONENT

    def stress(self, strain: float, strain_rate: float = 0.0) -> float:
        return self.stress_qs(strain) * self.rate_factor(strain_rate)

    def permanent_strain(self, peak: float) -> float:
        peak = min(max(peak, 0.0), 0.92)
        young = self.young
        if young <= 0.0:
            return peak
        return max(0.0, peak - self.stress_qs(peak) / young)

    def carrying(self, strain: float, hit_peak: float, strain_rate: float = 0.0) -> float:
        """Stress on a reload. Below the old peak the dart climbs back elastically."""
        residual = self.permanent_strain(hit_peak)
        if strain <= residual:
            return 0.0
        elastic = self.young * (strain - residual) * self.rate_factor(strain_rate)
        backbone = self.stress(max(strain, 0.0), strain_rate)
        if strain < hit_peak:
            return min(elastic, backbone)
        return backbone

    def strain_for_force(self, force: float, hit_peak: float, strain_rate: float, ceiling: float) -> float:
        """Smallest strain at which the reloaded curve carries `force`."""
        residual = self.permanent_strain(hit_peak)
        ceiling = min(max(ceiling, residual), 0.92)
        target = max(force, 0.0) / BORE_AREA
        if self.carrying(ceiling, hit_peak, strain_rate) <= target:
            return ceiling
        lo, hi = residual, ceiling
        for _ in range(28):
            mid = 0.5 * (lo + hi)
            if self.carrying(mid, hit_peak, strain_rate) < target:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    def skirt(self, permanent: float, axial_stress: float = 0.0) -> tuple[float, float, float]:
        """Friction, leak area, and contact pressure on the skirt land.

        The fresh drag is the measured (foam) or assumed preload. Crush removes
        it. Axial stress adds the radial pressure of a confined solid,
        ν/(1-ν) σ, while the land still touches the bore.
        """
        area = 2.0 * math.pi * self.radius * SKIRT_LENGTH
        preload = self.fresh_drag / (self.mu * area)
        retain = 1.0 - permanent / SKIRT_SEAL_STRAIN if SKIRT_SEAL_STRAIN > 0.0 else 1.0
        if retain < 0.0:
            gap = SKIRT_THICKNESS * min(-retain, 1.0)
            return 0.0, 2.0 * math.pi * self.radius * gap, 0.0
        nu = min(self.poisson, 0.49)
        poisson = (nu / (1.0 - nu)) * max(axial_stress, 0.0) if nu > 0.0 else 0.0
        pressure = preload * retain + poisson
        return self.mu * pressure * area, 0.0, pressure

    def energy(self, strain: float) -> float:
        """Energy absorbed up to `strain`, per dart (J)."""
        strain = min(max(strain, 0.0), 0.92)
        steps = 80
        acc = 0.0
        prev = 0.0
        for i in range(1, steps + 1):
            eps = strain * i / steps
            sig = self.stress_qs(eps)
            acc += 0.5 * (sig + prev) * (eps - strain * (i - 1) / steps)
            prev = sig
        return acc * BORE_AREA * self.length


def foam(phi_scale: float = 1.0) -> Solid:
    phi = min(0.6, max(0.05, (FOAM_DENSITY / SOLID_PU_DENSITY) * phi_scale))
    density = phi * SOLID_PU_DENSITY
    ed = max(0.45, 1.0 - 1.4 * phi)
    return Solid(
        name="PU foam",
        kind="foam",
        density=density,
        modulus=SOLID_PU_MODULUS,
        strength=SOLID_PU_STRENGTH,
        poisson=0.05,
        mu=MU_FOAM,
        fresh_drag=FOAM_DRAG,
        color="#c2410c",
        phi=phi,
        densify=ed,
    )


def elastomer() -> Solid:
    return Solid(
        name="Elastomer",
        kind="elastomer",
        density=1100.0,
        modulus=17.0e6,
        strength=8.0e6,
        poisson=0.49,
        mu=0.45,
        fresh_drag=0.85,  # assumed sliding drag, not measured on this launcher
        color="#0f766e",
    )


def polymer() -> Solid:
    return Solid(
        name="Rigid polymer",
        kind="polymer",
        density=900.0,
        modulus=1.4e9,
        strength=30.0e6,
        poisson=0.40,
        mu=0.20,
        fresh_drag=0.50,  # assumed sliding drag, not measured on this launcher
        color="#1e3a5f",
    )


CATALOG = {"foam": foam, "rubber": elastomer, "rigid": polymer}


def shell_buckling(modulus: float, thickness: float, radius: float, poisson: float = 0.40) -> tuple[float, float]:
    """Classical axial buckling stress of a thin cylinder, and a 0.3 knockdown.

    Polymer shells buckle well below the classical value. The knockdown is the
    usual first correction, not a measured imperfection.
    """
    denom = radius * math.sqrt(3.0 * (1.0 - poisson ** 2))
    classical = modulus * thickness / denom
    return classical, 0.3 * classical
