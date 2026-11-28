"""Constitutive prediction versus the chronograph, plus the structural checks.

The spring stiffness in the gas model is the calibrated launcher parameter.
The dart curve is not adjusted to these six speeds. Foam drag is the measured
1.4 N. Elastomer and polymer drags, the solid-polymer strengths, and the skirt
geometry are stated assumptions.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from constitutive import SOLID_PU_DENSITY, Solid, elastomer, foam, polymer, shell_buckling
from ia_model import IA_BARREL_CM, IA_SPEED, IA_SPEED_UNCERTAINTY, Blaster, constitutive_dart, simulate
from projectile_design import R, WALL

OUT = Path(__file__).resolve().parent / "outputs"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "#f7f6f3",
        "axes.facecolor": "#f7f6f3",
        "axes.edgecolor": "#44403c",
    }
)


def _speeds(dart, lengths: np.ndarray) -> np.ndarray:
    shot = simulate(Blaster(dart=dart), barrel_length=float(lengths[-1]) + 0.02, t_end=0.1)
    out = []
    for length in lengths:
        if shot.x_dart[-1] < length - 1e-4:
            out.append(np.nan)
            continue
        i = int(np.searchsorted(shot.x_dart, length))
        i = min(i, len(shot.v_dart) - 1)
        out.append(float(shot.v_dart[i]))
    return np.array(out)


def _rmse(pred: np.ndarray) -> float:
    mask = ~np.isnan(pred)
    if not mask.any():
        return float("nan")
    return float(np.sqrt(np.mean((pred[mask] - IA_SPEED[mask]) ** 2)))


def _curve(solid: Solid, n: int = 80) -> tuple[np.ndarray, np.ndarray]:
    strain = np.linspace(0.0, min(0.8, solid.densify + 0.05), n)
    stress = np.array([solid.stress_qs(float(e)) / 1e6 for e in strain])
    return strain, stress


def main() -> None:
    fresh = foam()
    rubber = elastomer()
    plastic = polymer()
    lengths = IA_BARREL_CM / 100.0
    phenom = _speeds(Blaster().dart, lengths)
    pred = _speeds(constitutive_dart(fresh), lengths)
    hit = 25.0
    crushed = _speeds(constitutive_dart(fresh, hit_force=hit), lengths)
    peak = fresh.strain_for_force(hit, 0.0, 0.0, 0.92)
    residual = fresh.permanent_strain(peak)
    friction, leak, pressure = fresh.skirt(residual)

    print("Axial curve, not fitted to the chronograph")
    for solid in (fresh, rubber, plastic):
        print(
            f"  {solid.name:16} mass {solid.mass*1000:5.2f} g  "
            f"E {solid.young/1e6:8.2f} MPa  plateau/yield {solid.plateau/1e6:6.2f} MPa  "
            f"fresh drag {solid.fresh_drag:4.2f} N"
        )
    print(
        f"Foam after a {hit:.0f} N hit: peak strain {peak:.3f}, "
        f"permanent set {residual:.3f}, skirt drag {friction:.2f} N, "
        f"leak {math_diameter(leak):.2f} mm"
    )
    print(f"{'L cm':>8} {'data':>8} {'spring':>8} {'foam':>8} {'crushed':>8}")
    for length, measured, a, b, c in zip(IA_BARREL_CM, IA_SPEED, phenom, pred, crushed):
        print(f"{length:8.1f} {measured:8.0f} {_fmt(a):>8} {_fmt(b):>8} {_fmt(c):>8}")
    print(f"RMSE  spring model {_rmse(phenom):5.1f} m/s   constitutive foam {_rmse(pred):5.1f} m/s")
    print("The spring model is calibrated. The foam column is a prediction.")

    classical, knocked = shell_buckling(plastic.modulus, WALL, R, plastic.poisson)
    nose = _nose(400.0)
    skin = _nose(140.0)
    print(
        f"PP shell buckling  classical {classical/1e6:.0f} MPa  "
        f"with 0.3 knockdown {knocked/1e6:.0f} MPa  "
        f"at a 20 N launch load {20.0 / _wall_area()/1e6:.2f} MPa"
    )
    print(
        f"Crush energy to densification  "
        f"140 kg/m3 skin {skin.energy(skin.densify):.2f} J per 16 mm  "
        f"400 kg/m3 core {nose.energy(nose.densify):.2f} J per 16 mm"
    )

    _figure(fresh, rubber, plastic, lengths, phenom, pred, crushed, peak, residual)
    print(f"wrote {OUT / 'paper_constitutive.png'}")


def _nose(density: float) -> Solid:
    phi = density / SOLID_PU_DENSITY
    return Solid(
        name="nose",
        kind="foam",
        density=density,
        modulus=45.0e6,
        strength=6.0e6,
        poisson=0.05,
        mu=0.35,
        fresh_drag=1.4,
        length=0.016,
        phi=phi,
        densify=max(0.45, 1.0 - 1.4 * phi),
    )


def _wall_area() -> float:
    r_in = R - WALL
    return math_pi_ring(R, r_in)


def math_pi_ring(outer: float, inner: float) -> float:
    return np.pi * (outer ** 2 - inner ** 2)


def math_diameter(area: float) -> float:
    if area <= 0.0:
        return 0.0
    return 2000.0 * np.sqrt(area / np.pi)


def _fmt(value: float) -> str:
    if np.isnan(value):
        return "stop"
    return f"{value:8.1f}"


def _figure(fresh, rubber, plastic, lengths, phenom, pred, crushed, peak, residual) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.2))

    ax = axes[0]
    for solid, color in ((fresh, "#c2410c"), (rubber, "#0f766e"), (plastic, "#1e3a5f")):
        strain, stress = _curve(solid)
        ax.plot(strain * 100.0, stress, color=color, lw=1.8, label=solid.name)
    # Unload path after the 10 N hit on the foam.
    s_peak = fresh.stress_qs(peak) / 1e6
    ax.plot([peak * 100.0, residual * 100.0], [s_peak, 0.0], color="#c2410c", lw=1.2, ls="--")
    ax.scatter([residual * 100.0], [0.0], color="#c2410c", s=18, zorder=3)
    ax.set_xlim(0, 80)
    ax.set_ylim(0, 1.2)
    ax.set_xlabel("compressive strain (%)")
    ax.set_ylabel("stress (MPa)")
    ax.set_title("Axial curve")
    ax.legend(frameon=False, fontsize=9)
    ax.text(0.98, 0.05, "dashed: unload after 25 N", transform=ax.transAxes, ha="right", fontsize=8, color="#57534e")

    ax = axes[1]
    cm = lengths * 100.0
    ax.errorbar(cm, IA_SPEED, yerr=IA_SPEED_UNCERTAINTY, fmt="o", color="#9a3412", ms=5, capsize=3, label="chronograph")
    ax.plot(cm, phenom, color="#1e3a5f", lw=1.6, label="calibrated spring model")
    ax.plot(cm, pred, color="#c2410c", lw=1.8, label="foam column, prediction")
    ax.plot(cm, crushed, color="#c2410c", lw=1.3, ls="--", label="same foam after 25 N")
    ax.set_xlabel("barrel length (cm)")
    ax.set_ylabel("exit speed (m/s)")
    ax.set_title("Validation")
    ax.legend(frameon=False, fontsize=8)

    ax = axes[2]
    strains = np.linspace(0.0, 0.4, 50)
    drags, leaks = [], []
    for eps in strains:
        drag, leak, _p = fresh.skirt(float(eps))
        drags.append(drag)
        leaks.append(math_diameter(leak))
    ax.plot(strains * 100.0, drags, color="#1e3a5f", lw=1.8, label="skirt drag")
    ax.set_xlabel("permanent strain (%)")
    ax.set_ylabel("drag (N)", color="#1e3a5f")
    ax2 = ax.twinx()
    ax2.plot(strains * 100.0, leaks, color="#9a3412", lw=1.6, label="leak diameter")
    ax2.set_ylabel("equivalent leak (mm)", color="#9a3412")
    ax2.spines["right"].set_visible(True)
    ax.set_title("Skirt after a hit")
    ax.set_xlim(0, 40)

    fig.tight_layout()
    fig.savefig(OUT / "paper_constitutive.png", dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    main()
