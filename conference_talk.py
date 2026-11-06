"""Conference video: barrel length, foam compliance, and seal quality.

One 16:9 talk, suitable to play in a symposium slot.

    .venv/bin/python conference_talk.py --frames
    .venv/bin/python conference_talk.py

Writes outputs/conference_talk.mp4. Preview stills go to outputs/talk_preview/.
"""

from __future__ import annotations

import math
import shutil
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FFMpegWriter, FuncAnimation
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon, Rectangle

from ia_model import (
    IA_BARREL_CM,
    IA_DART,
    IA_SPEED,
    IA_SPEED_UNCERTAINTY,
    MATERIALS,
    Blaster,
    simulate,
)

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"
PREVIEW = OUT / "talk_preview"
BUILD = OUT / "talk_build"

BG = "#f7f6f3"
INK = "#1c1917"
MUTED = "#57534e"
RULE = "#d6d3d1"
BLUE = "#1e3a5f"
RUST = "#9a3412"
PALE_UP = "#e6efe8"
PALE_DOWN = "#f8ece6"
PATM = 101325.0
PRESSURE_NORM = TwoSlopeNorm(vmin=70e3, vcenter=PATM, vmax=280e3)
CMAP = plt.get_cmap("RdBu_r")

# Representative cases. Mass is fixed so the comparison is compliance and seal,
# not inertia. Moduli are order-of-magnitude assignments, not a fitted test.
CASE_ORDER = ("rigid", "rubber", "foam", "distorted")
CASE_LABEL = {
    "rigid": "Rigid polymer",
    "rubber": "Elastomer",
    "foam": "PU foam, pristine",
    "distorted": "PU foam, damaged",
}
CASE_COLOR = {
    "rigid": "#1e3a5f",
    "rubber": "#0f766e",
    "foam": "#b45309",
    "distorted": "#9f1239",
}

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 12,
        "axes.labelsize": 13,
        "axes.titlesize": 14,
        "axes.linewidth": 0.8,
        "axes.edgecolor": "#44403c",
        "axes.labelcolor": INK,
        "axes.facecolor": BG,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titlelocation": "left",
        "text.color": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "figure.facecolor": BG,
        "savefig.facecolor": BG,
    }
)


def modulus(dart, area: float) -> float:
    """Uniaxial compressive modulus implied by the contact spring, E = k L / A."""
    return dart.stiffness * dart.length / area


def format_modulus(value: float) -> str:
    if value >= 1e9:
        return f"{value / 1e9:.1f} GPa"
    if value >= 1e7:
        return f"{value / 1e6:.0f} MPa"
    if value >= 1e5:
        return f"{value / 1e6:.2f} MPa"
    return f"{value / 1e3:.0f} kPa"


def sample(shot, time: float) -> dict:
    t = float(np.clip(time, shot.t[0], shot.t[-1]))
    out = {"t": t}
    for name in (
        "x_plunger",
        "v_plunger",
        "x_dart",
        "v_dart",
        "p_plunger",
        "p_barrel",
        "compression",
        "friction",
    ):
        out[name] = float(np.interp(t, shot.t, getattr(shot, name)))
    return out


def works(shot, blaster) -> dict:
    force = (shot.p_barrel - blaster.patm) * blaster.area_barrel
    net = force - shot.friction
    work = float(np.trapezoid(net, shot.x_dart))
    kinetic = 0.5 * blaster.dart.mass * shot.v_dart**2
    return {"work": work, "kinetic": kinetic, "force": force}


def _long_shot(blaster: Blaster):
    """One long-barrel shot, plus exit speed at each measured length."""
    shot = simulate(blaster, barrel_length=0.62, t_end=0.05)
    speeds = []
    for length in IA_BARREL_CM / 100.0:
        i = int(np.searchsorted(shot.x_dart, length))
        if i >= len(shot.x_dart) or shot.x_dart[-1] < length - 1e-3:
            speeds.append(np.nan)
        else:
            speeds.append(float(shot.v_dart[i]))
    im = int(np.argmax(shot.v_dart))
    return shot, np.array(speeds), float(shot.x_dart[im]), float(shot.v_dart[im])


class Study:
    def __init__(self):
        # The spring rate was not measured. It is the single calibrated parameter:
        # choose k to minimize the RMS difference from the six chronograph means.
        self.k_grid = np.arange(600, 1601, 100)
        self.calib = []
        best = None
        for k in self.k_grid:
            shot, speeds, peak_x, peak_v = _long_shot(Blaster(spring_k=float(k)))
            if np.isnan(speeds).any():
                continue
            rmse = float(np.sqrt(np.mean((speeds - IA_SPEED) ** 2)))
            row = {"k": float(k), "rmse": rmse, "speeds": speeds, "peak_x": peak_x, "peak_v": peak_v, "shot": shot}
            self.calib.append(row)
            if best is None or rmse < best["rmse"]:
                best = row
        self.k_hat = best["k"]
        self.blaster = Blaster(spring_k=self.k_hat)
        self.shot = best["shot"]
        self.model_at_data = best["speeds"]
        self.rmse = best["rmse"]
        self.residuals = self.model_at_data - IA_SPEED
        self.peak_x = best["peak_x"]
        self.peak_v = best["peak_v"]
        self.peak_i = int(np.argmax(self.shot.v_dart))
        self.peak_span = (
            min(row["peak_x"] for row in self.calib),
            max(row["peak_x"] for row in self.calib),
        )
        self.area = self.blaster.area_barrel
        self.balance = works(self.shot, self.blaster)
        self.cases = []
        for key in CASE_ORDER:
            dart = replace(MATERIALS[key], name=CASE_LABEL[key], color=CASE_COLOR[key])
            shot = simulate(Blaster(dart=dart), barrel_length=0.30, t_end=0.06)
            self.cases.append((key, dart, shot))
        self.friction_curves = []
        for friction, label in ((0.7, "0.7 N"), (1.4, "1.4 N, measured"), (2.8, "2.8 N")):
            dart = replace(IA_DART, friction=friction)
            shot = simulate(Blaster(dart=dart), barrel_length=0.62, t_end=0.05)
            im = int(np.argmax(shot.v_dart))
            self.friction_curves.append((label, shot, float(shot.x_dart[im]), float(shot.v_dart[im])))
        foam = MATERIALS["foam"]
        base_v = simulate(Blaster(spring_k=self.k_hat, dart=foam), barrel_length=0.30).exit_speed
        probes = [
            ("Drag × 2", replace(foam, friction=2.8), {}),
            ("Leak, 2.5 mm", replace(foam, leak_diameter=0.0025), {}),
            ("Drag × 1/2", replace(foam, friction=0.7), {}),
            ("Orifice Cd 0.50", foam, {"discharge": 0.5}),
            ("Modulus × 1/2", replace(foam, stiffness=foam.stiffness * 0.5), {}),
            ("Modulus × 2", replace(foam, stiffness=foam.stiffness * 2), {}),
        ]
        self.tornado = []
        for label, dart, extra in probes:
            speed = simulate(Blaster(spring_k=self.k_hat, dart=dart, **extra), barrel_length=0.30).exit_speed
            self.tornado.append((label, speed - base_v))
        self.tornado.sort(key=lambda item: item[1])
        self.foam_baseline = base_v

    def report(self):
        ke = float(self.balance["kinetic"][self.peak_i])
        work = float(np.interp(self.shot.x_dart[self.peak_i], self.shot.x_dart, 
                               np.concatenate([[0], np.cumsum(np.diff(self.shot.x_dart) * 0.5 * (
                                   (self.balance["force"] - self.shot.friction)[1:]
                                   + (self.balance["force"] - self.shot.friction)[:-1]
                               ))])))
        print(f"calibrated k {self.k_hat:.0f} N/m, rmse {self.rmse:.1f} m/s")
        print(f"peak {self.peak_v:.1f} m/s at {self.peak_x * 100:.1f} cm")
        print("tornado Δv at 30 cm:", ", ".join(f"{n} {d:+.1f}" for n, d in self.tornado))
        print(f"net work to peak {work:.2f} J, kinetic {ke:.2f} J")
        for key, dart, shot in self.cases:
            strain = shot.compression.max() / dart.length
            print(
                f"{dart.name:22} {shot.exit_speed:5.1f} m/s  "
                f"E {format_modulus(modulus(dart, self.area)):>8}  "
                f"strain {strain * 100:4.1f}%"
            )


def _new(claim_lines: int = 1):
    fig = plt.figure(figsize=(16, 9), dpi=120)
    return fig


def _kicker(fig, section: str, claim: str):
    fig.text(0.055, 0.945, section.upper(), fontsize=11, color=BLUE)
    fig.text(0.055, 0.885, claim, fontsize=20, color=INK)
    fig.add_artist(plt.Line2D([0.055, 0.945], [0.855, 0.855], transform=fig.transFigure, color=RULE, lw=0.9))


def _footer(fig, text: str):
    fig.text(0.055, 0.028, text, fontsize=10, color=MUTED)


def _style_ax(ax):
    ax.set_facecolor(BG)
    ax.grid(True, color="#e7e5e4", lw=0.6, zorder=0)
    ax.tick_params(labelsize=11)


def _pressure_color(pressure: float):
    return CMAP(PRESSURE_NORM(pressure))


def _spring(ax, x0, x1, y, amp):
    if x1 - x0 < 0.4:
        return
    xs = np.linspace(x0, x1, 70)
    ys = y + amp * np.sin((xs - x0) / (x1 - x0) * 7 * 2 * math.pi)
    ax.plot(xs, ys, color="#44403c", lw=1.3, solid_capstyle="round", zorder=3)


def _dart(ax, x_cm, rest_cm, compression_cm, half_h, color):
    length = max(rest_cm - compression_cm, 0.5 * rest_cm)
    scale = math.sqrt(rest_cm / length)
    h = min(half_h * scale, half_h * 1.45)
    tip = min(0.85, 0.26 * length)
    body = max(length - tip, 0.35)
    ax.add_patch(
        Polygon(
            [
                (x_cm, -h * 0.7),
                (x_cm + body, -h),
                (x_cm + length, 0.0),
                (x_cm + body, h),
                (x_cm, h * 0.7),
            ],
            closed=True,
            facecolor=color,
            edgecolor="#292524",
            lw=0.7,
            zorder=4,
        )
    )


def _draw_launcher(ax, study: Study, state: dict, show_ticks: bool = True):
    b = study.blaster
    stroke = b.stroke * 100
    tube = b.tube_length * 100
    front = -tube
    back = -(tube + stroke)
    head = back + state["x_plunger"] * 100
    barrel_h = 0.42
    plunger_h = 0.70
    x_dart = state["x_dart"] * 100
    peak = study.peak_x * 100

    ax.set_xlim(-13, 64)
    ax.set_ylim(-1.35, 1.55)
    ax.set_yticks([])
    ax.set_xlabel("Position (cm). Vertical scale is exaggerated.")
    ax.axvspan(0, peak, color=PALE_UP, zorder=0)
    ax.axvspan(peak, 62, color=PALE_DOWN, zorder=0)

    ax.add_patch(Rectangle((back, -plunger_h), stroke, 2 * plunger_h, facecolor="#eceae6",
                           edgecolor="#44403c", lw=1.0, zorder=1))
    if front - head > 0.05:
        ax.add_patch(Rectangle((head, -plunger_h + 0.06), front - head, 2 * plunger_h - 0.12,
                               facecolor=_pressure_color(state["p_plunger"]), edgecolor="none", zorder=2))
    ax.add_patch(Rectangle((head - 0.5, -plunger_h + 0.08), 0.62, 2 * plunger_h - 0.16,
                           facecolor="#57534e", edgecolor="#292524", lw=0.5, zorder=3))
    _spring(ax, back - 2.8, head - 0.5, 0, 0.22)
    ax.add_patch(Rectangle((front, -barrel_h * 0.5), tube, barrel_h, facecolor=_pressure_color(state["p_plunger"]),
                           edgecolor="#44403c", lw=0.8, zorder=2))
    ax.add_patch(Rectangle((0, -barrel_h), 60, 2 * barrel_h, facecolor="#f3f1ec",
                           edgecolor="#44403c", lw=1.1, zorder=1))
    if x_dart > 0.1:
        ax.add_patch(Rectangle((0, -barrel_h + 0.05), min(x_dart, 60), 2 * barrel_h - 0.1,
                               facecolor=_pressure_color(state["p_barrel"]), edgecolor="none", zorder=2))
    _dart(ax, x_dart, b.dart.length * 100, state["compression"] * 100, 0.30, "#b45309")
    ax.plot([peak, peak], [-0.85, barrel_h + 0.05], color="#3f6212", lw=1.1, zorder=3)
    ax.text(peak - 0.5, 0.95, "crossover", ha="right", va="bottom", fontsize=10, color="#3f6212")
    if show_ticks:
        for length in IA_BARREL_CM:
            ax.plot([length, length], [-barrel_h, barrel_h], color="#a8a29e", lw=0.6, ls=(0, (2, 2)), zorder=3)
            ax.text(length, -0.95, f"{length:g}", ha="center", va="top", fontsize=8, color=MUTED)
    ax.text(head, plunger_h + 0.08, "plunger", ha="center", fontsize=9, color=MUTED)
    ax.add_patch(Rectangle((46.2, 1.18), 1.15, 0.22, facecolor=_pressure_color(230e3), edgecolor="#44403c", lw=0.4))
    ax.text(47.6, 1.29, "above atmosphere", fontsize=9, color=MUTED, va="center")
    ax.add_patch(Rectangle((56.6, 1.18), 1.15, 0.22, facecolor=_pressure_color(70e3), edgecolor="#44403c", lw=0.4))
    ax.text(58.0, 1.29, "below", fontsize=9, color=MUTED, va="center")
    seated = state["x_plunger"] >= b.stroke - 1e-3
    ax.text(62.5, -1.2, f"t = {state['t'] * 1000:.1f} ms    {state['v_dart']:.0f} m/s    time ×400",
            ha="right", va="bottom", fontsize=10, color=MUTED)
    ax.text(-12.5, -1.2, "plunger seated" if seated else "plunger still moving", fontsize=10, color=MUTED)
    _style_ax(ax)
    ax.grid(False)


def _speed_axes(ax, study: Study, x_now_cm: float | None, v_now: float | None):
    peak = study.peak_x * 100
    ax.axvspan(0, peak, color=PALE_UP, zorder=0)
    ax.axvspan(peak, 62, color=PALE_DOWN, zorder=0)
    ax.plot(study.shot.x_dart * 100, study.shot.v_dart, color=BLUE, lw=2.0, zorder=3, label="Model")
    ax.errorbar(
        IA_BARREL_CM, IA_SPEED, yerr=IA_SPEED_UNCERTAINTY,
        fmt="o", color=RUST, ms=5.5, lw=1, capsize=3, zorder=4, label="Measured mean",
    )
    ax.plot([peak], [study.peak_v], "o", color="#3f6212", ms=6, zorder=5)
    if x_now_cm is not None:
        ax.axvline(x_now_cm, color=INK, lw=0.8, ls=":")
        ax.plot([x_now_cm], [v_now], "o", color=INK, ms=6, zorder=5)
    ax.set_xlim(0, 60)
    ax.set_ylim(0, 90)
    ax.set_xlabel("Barrel length (cm)")
    ax.set_ylabel("Exit speed (m/s)")
    ax.set_title("Exit speed if the muzzle is at this station")
    ax.legend(frameon=False, fontsize=10, loc="upper left")
    _style_ax(ax)


def _force_axes(ax, study: Study, x_now_cm: float | None):
    peak = study.peak_x * 100
    force = (study.shot.p_barrel - PATM) * study.area
    ax.axvspan(0, peak, color=PALE_UP, zorder=0)
    ax.axvspan(peak, 62, color=PALE_DOWN, zorder=0)
    ax.plot(study.shot.x_dart * 100, force, color=BLUE, lw=2.0, label=r"$(p-p_{atm})A$")
    ax.plot(study.shot.x_dart * 100, study.shot.friction, color=RUST, lw=2.0, label=r"$F_k$")
    ax.axhline(0, color="#a8a29e", lw=0.7)
    if x_now_cm is not None:
        ax.axvline(x_now_cm, color=INK, lw=0.8, ls=":")
    ax.set_xlim(0, 60)
    ax.set_ylim(-8, 24)
    ax.set_xlabel("Distance down the barrel (cm)")
    ax.set_ylabel("Axial force (N)")
    ax.set_title(r"Net force  $F=(p-p_{atm})A-F_k$")
    ax.legend(frameon=False, fontsize=10, loc="upper right")
    _style_ax(ax)


def _mechanism_sentence(study: Study, state: dict) -> str:
    force = (state["p_barrel"] - PATM) * study.area
    friction = state["friction"]
    x = state["x_dart"]
    speed = state["v_dart"]
    if x < 0.01 and speed < 2:
        return "The dart does not move until the bore force exceeds the measured friction."
    if x < study.peak_x - 0.01 and force > friction:
        return f"Bore force {force:.0f} N exceeds friction {friction:.1f} N. Added barrel still raises exit speed."
    if abs(x - study.peak_x) <= 0.015:
        return f"Crossover at {study.peak_x * 100:.0f} cm. Exit speed is highest here, {study.peak_v:.0f} m/s."
    if speed > 0.4 and state["p_barrel"] < PATM:
        return f"The bore is below atmosphere, so the air pulls backward. Speed has fallen to {speed:.0f} m/s."
    if speed > 0.4:
        return f"Bore force is {force:.1f} N, below friction. From here a longer barrel exits more slowly."
    return "The dart stops inside a barrel past the crossover. Further length does not raise exit speed."


def slide_title(study: Study, path: Path):
    fig = _new()
    fig.text(0.08, 0.62, "EXIT VELOCITY OF A PNEUMATIC LAUNCHER", fontsize=13, color=BLUE)
    fig.text(0.08, 0.50, "Barrel length, foam compliance,\nand seal quality", fontsize=32, color=INK, linespacing=1.25)
    fig.text(
        0.08, 0.30,
        "One calibrated parameter, checked against six chronograph means,\nthen a sensitivity study of compliance, friction, and seal leak.",
        fontsize=16, color=MUTED, linespacing=1.45,
    )
    fig.text(0.08, 0.12, "Projectile mass fixed at 1.0 g    ·    six barrel lengths    ·    five trials each", fontsize=13, color=INK)
    fig.savefig(path, dpi=120)
    plt.close(fig)


def slide_question(study: Study, path: Path):
    fig = _new()
    _kicker(fig, "Observation", "Exit speed rises with barrel length, then falls.")
    y = 0.80
    rows = [
        (0.055, "Held fixed", BLUE, 13, 0.040),
        (0.040, "Plunger   15 mm radius, 50 mm stroke", INK, 14, 0.038),
        (0.040, "Barrel   6.4 mm radius", INK, 14, 0.038),
        (0.040, "Dart   1.0 g, length 36 mm", INK, 14, 0.038),
        (0.040, "Friction   1.4 N, from a drag test", INK, 14, 0.038),
        (0.040, "Same spring and barrel material", INK, 14, 0.055),
        (0.055, "Varied", BLUE, 13, 0.040),
        (0.040, "Barrel length, 7.5 cm to 45 cm", INK, 14, 0.038),
        (0.040, "Lengths past 22.5 cm are taped joints", INK, 14, 0.055),
        (0.055, "Hypothesis", BLUE, 13, 0.040),
        (0.040, "Added length helps only while the pressure", INK, 14, 0.034),
        (0.040, "force still exceeds friction.", INK, 14, 0.034),
    ]
    for gap, text, color, size, drop in rows:
        y -= gap
        fig.text(0.055, y, text, fontsize=size, color=color, va="top")
    ax = fig.add_axes([0.48, 0.16, 0.46, 0.60])
    ax.errorbar(IA_BARREL_CM, IA_SPEED, yerr=IA_SPEED_UNCERTAINTY, fmt="-o", color=RUST, ms=7, lw=1.6, capsize=3)
    ax.annotate("measured maximum", xy=(30, 65), xytext=(34, 78), fontsize=11, color=RUST,
                arrowprops=dict(arrowstyle="-", color=RUST, lw=0.8))
    ax.set_xlim(0, 50)
    ax.set_ylim(0, 90)
    ax.set_xlabel("Barrel length (cm)")
    ax.set_ylabel("Exit speed (m/s)")
    ax.set_title("Chronograph means, n = 5")
    _style_ax(ax)
    _footer(fig, "Uncertainty on each mean is 4 m/s, from a single-shot uncertainty of 10 m/s divided by √5. Barrel length uncertainty is 0.5 mm.")
    fig.savefig(path, dpi=120)
    plt.close(fig)


def _mechanism_figure():
    fig = _new()
    _kicker(fig, "Mechanism", "The dart speeds up only while bore force exceeds friction.")
    grid = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0], hspace=0.42, wspace=0.26,
                            left=0.07, right=0.97, top=0.78, bottom=0.12)
    ax_s = fig.add_subplot(grid[0, :])
    ax_v = fig.add_subplot(grid[1, 0])
    ax_f = fig.add_subplot(grid[1, 1])
    return fig, ax_s, ax_v, ax_f


def draw_mechanism(fig, axes, study: Study, time: float):
    ax_s, ax_v, ax_f = axes
    for ax in axes:
        ax.cla()
    state = sample(study.shot, time)
    _draw_launcher(ax_s, study, state)
    _speed_axes(ax_v, study, state["x_dart"] * 100, state["v_dart"])
    _force_axes(ax_f, study, state["x_dart"] * 100)
    # Replace the standing claim with the live sentence, kept in one place.
    if getattr(fig, "_live", None) is None:
        fig._live = fig.text(0.055, 0.815, "", fontsize=13, color=MUTED)
    fig._live.set_text(_mechanism_sentence(study, state))


def slide_validation(study: Study, path: Path):
    fig = _new()
    _kicker(fig, "Calibration", "One free parameter cannot put the maximum on the measured barrel.")
    ax_l = fig.add_axes([0.08, 0.18, 0.38, 0.56])
    ax_r = fig.add_axes([0.56, 0.18, 0.38, 0.56])
    ks = [row["k"] for row in study.calib]
    rmses = [row["rmse"] for row in study.calib]
    ax_l.plot(ks, rmses, color=BLUE, lw=2.0, marker="o", ms=5)
    ax_l.plot([study.k_hat], [study.rmse], "o", color=RUST, ms=8, zorder=4)
    ax_l.annotate(
        f"minimum, {study.k_hat:.0f} N/m\nRMSE {study.rmse:.0f} m/s",
        xy=(study.k_hat, study.rmse), xytext=(study.k_hat + 80, study.rmse + 8),
        fontsize=11, color=RUST, arrowprops=dict(arrowstyle="-", color=RUST, lw=0.8),
    )
    ax_l.set_xlabel("Spring rate (N/m)")
    ax_l.set_ylabel("RMS difference from the six means (m/s)")
    ax_l.set_title("Least squares on the unmeasured spring")
    _style_ax(ax_l)
    colors = [BLUE if r >= 0 else RUST for r in study.residuals]
    ax_r.bar(IA_BARREL_CM, study.residuals, width=3.2, color=colors, zorder=3)
    ax_r.axhline(0, color=INK, lw=0.8)
    ax_r.axhspan(-IA_SPEED_UNCERTAINTY, IA_SPEED_UNCERTAINTY, color="#e7e5e4", zorder=0)
    ax_r.set_xlabel("Barrel length (cm)")
    ax_r.set_ylabel("Model − measured (m/s)")
    ax_r.set_title("Residual after calibration")
    _style_ax(ax_r)
    lo, hi = study.peak_span
    _footer(
        fig,
        f"Grey band is the ±4 m/s uncertainty on the mean. From {ks[0]:.0f} to {ks[-1]:.0f} N/m the crossover only moves from {lo*100:.0f} to {hi*100:.0f} cm. "
        "The sign change in the residual is a structural miss, not a spring-rate miss.",
    )
    fig.savefig(path, dpi=120)
    plt.close(fig)


def slide_sensitivity(study: Study, path: Path):
    fig = _new()
    _kicker(fig, "Sensitivity", "Friction and seal quality move the exit speed. Foam modulus barely does.")
    ax = fig.add_axes([0.28, 0.18, 0.62, 0.58])
    labels = [name for name, _d in study.tornado]
    deltas = [d for _n, d in study.tornado]
    colors = [RUST if d < 0 else BLUE for d in deltas]
    ax.barh(labels, deltas, color=colors, height=0.62, zorder=3)
    ax.axvline(0, color=INK, lw=0.8)
    for name, delta in study.tornado:
        ax.text(delta + (0.4 if delta >= 0 else -0.4), name, f"{delta:+.0f} m/s",
                va="center", ha="left" if delta >= 0 else "right", fontsize=11, color=INK)
    span = max(abs(min(deltas)), abs(max(deltas))) + 6
    ax.set_xlim(-span, span)
    ax.set_xlabel(f"Change in exit speed at 30 cm, from {study.foam_baseline:.0f} m/s for pristine foam")
    ax.set_title("One-at-a-time perturbation, mass and bore fixed")
    _style_ax(ax)
    _footer(
        fig,
        "Drag is the measured 1.4 N, halved or doubled. Leak is an equivalent orifice opened in an otherwise pristine dart. "
        "Modulus changes do not retune the friction coefficient.",
    )
    fig.savefig(path, dpi=120)
    plt.close(fig)


def _materials_figure():
    fig = _new()
    _kicker(fig, "Material response", "At fixed mass, compliance and a poor seal lower the exit speed.")
    grid = fig.add_gridspec(4, 2, height_ratios=[1, 1, 1, 1.05], width_ratios=[1.25, 1],
                            hspace=0.55, wspace=0.22, left=0.06, right=0.97, top=0.76, bottom=0.14)
    rows = [fig.add_subplot(grid[i, 0]) for i in range(4)]
    ax_v = fig.add_subplot(grid[:, 1])
    return fig, rows, ax_v


def draw_materials(fig, rows, ax_v, study: Study, time: float):
    for ax in rows:
        ax.cla()
    ax_v.cla()
    barrel_cm = 30.0
    for ax, (key, dart, shot) in zip(rows, study.cases):
        state = sample(shot, min(time, shot.t[-1]))
        left = shot.exited and time >= shot.t[-1] - 1e-9
        x_cm = barrel_cm + 2.0 if left else state["x_dart"] * 100
        h = 0.46
        ax.set_xlim(-1, 40)
        ax.set_ylim(-1.15, 1.05)
        ax.set_yticks([])
        ax.add_patch(Rectangle((0, -h), barrel_cm, 2 * h, facecolor="#f3f1ec", edgecolor="#44403c", lw=0.9, zorder=1))
        if 0.2 < state["x_dart"] * 100 < barrel_cm and not left:
            ax.add_patch(Rectangle((0, -h + 0.05), state["x_dart"] * 100, 2 * h - 0.1,
                                   facecolor=_pressure_color(state["p_barrel"]), edgecolor="none", zorder=2))
        _dart(ax, x_cm, dart.length * 100, state["compression"] * 100, 0.32, dart.color)
        ax.plot([barrel_cm, barrel_cm], [-h - 0.1, h + 0.1], color=INK, lw=0.8)
        strain = state["compression"] / dart.length
        where = "exited" if left or state["x_dart"] >= 0.30 else "in bore"
        ax.set_title(
            f"{dart.name}      {state['v_dart']:.0f} m/s      ε = {strain * 100:.0f}%      {where}",
            loc="left", fontsize=11, color=dart.color, pad=2,
        )
        if key == "distorted" and state["p_barrel"] > PATM + 3000 and not left:
            ax.text(x_cm, 0.78, "blow-by", fontsize=8, color=BLUE, ha="center")
        ax.tick_params(labelsize=8)
        _style_ax(ax)
        ax.grid(False)
    rows[-1].set_xlabel("Distance along a 30 cm barrel (cm)")

    for key, dart, shot in study.cases:
        ax_v.plot(shot.x_dart * 100, shot.v_dart, color=dart.color, lw=2.0, label=dart.name)
        state = sample(shot, min(time, shot.t[-1]))
        x_mark = 30.0 if shot.exited and time >= shot.t[-1] - 1e-9 else state["x_dart"] * 100
        ax_v.plot([x_mark], [state["v_dart"]], "o", color=dart.color, ms=6)
    ax_v.axvline(30, color=INK, lw=0.8, ls="--")
    ax_v.text(29.4, 4, "muzzle", ha="right", fontsize=9, color=MUTED)
    ax_v.set_xlim(0, 34)
    ax_v.set_ylim(0, 80)
    ax_v.set_xlabel("Distance (cm)")
    ax_v.set_ylabel("Speed (m/s)")
    ax_v.set_title("Same spring, same barrel, same mass")
    ax_v.legend(frameon=False, fontsize=9, loc="upper right")
    _style_ax(ax_v)
    if getattr(fig, "_mat_foot", None) is None:
        fig._mat_foot = True
        fig.text(0.055, 0.058, r"Contact law   $F_k = F_0\,(1+\alpha\,\Delta p/p_{atm})\,(1+2\delta/L)$.    Moduli $E=kL/A$ are assigned, not measured.",
                 fontsize=10, color=MUTED)
        fig.text(0.055, 0.028, "1.4 GPa rigid    ·    17 MPa elastomer    ·    0.70 MPa pristine foam    ·    0.56 MPa damaged foam, plus a 2.2 mm equivalent leak.",
                 fontsize=10, color=MUTED)


def slide_close(study: Study, path: Path):
    fig = _new()
    _kicker(fig, "Implication", "Lengthen the barrel only up to the force crossover.")
    speeds = {key: shot.exit_speed for key, _d, shot in study.cases}
    blocks = [
        (f"{study.peak_x * 100:.0f} cm", "model crossover", f"{study.peak_v:.0f} m/s exit speed"),
        ("30 cm", "measured maximum", "65 ± 4 m/s"),
        (f"{speeds['foam'] - speeds['distorted']:.0f} m/s", "lost to foam damage", f"{speeds['distorted']:.0f} vs {speeds['foam']:.0f} m/s at 30 cm"),
    ]
    for i, (big, mid, small) in enumerate(blocks):
        x = 0.08 + i * 0.30
        fig.text(x, 0.58, big, fontsize=36, color=INK)
        fig.text(x, 0.50, mid, fontsize=14, color=BLUE)
        fig.text(x, 0.44, small, fontsize=13, color=MUTED)
    fig.text(
        0.08, 0.24,
        "Least squares selects the spring, and the residual still changes sign along the barrel.\n"
        "The crossover is set by swept volume and friction, so a stiffer spring lifts every length together.\n"
        "Foam damage costs exit speed through drag and leak. A factor of two in modulus does not.",
        fontsize=15, color=INK, linespacing=1.55,
    )
    _footer(fig, "Mass, bore, plunger, and the 1.4 N drag are measured. The spring is calibrated. Moduli and the damaged-foam leak are assigned.")
    fig.savefig(path, dpi=120)
    plt.close(fig)


def _encode_still(png: Path, seconds: float, mp4: Path):
    subprocess.run(
        [
            "ffmpeg", "-y", "-loglevel", "error",
            "-loop", "1", "-framerate", "12", "-i", str(png),
            "-t", f"{seconds}",
            "-c:v", "libx264", "-pix_fmt", "yuv420p", "-r", "12",
            str(mp4),
        ],
        check=True,
    )


def _save_animation(fig, update, frames, mp4: Path):
    anim = FuncAnimation(fig, update, frames=frames, blit=False)
    anim.save(
        mp4,
        writer=FFMpegWriter(fps=12, bitrate=6000, extra_args=["-pix_fmt", "yuv420p"]),
        dpi=120,
    )
    plt.close(fig)


def render_frames(study: Study):
    PREVIEW.mkdir(parents=True, exist_ok=True)
    slide_title(study, PREVIEW / "01_title.png")
    slide_question(study, PREVIEW / "02_question.png")
    fig, *axes = _mechanism_figure()
    draw_mechanism(fig, axes, study, float(study.shot.t[study.peak_i]))
    fig.savefig(PREVIEW / "03_mechanism_peak.png", dpi=120)
    draw_mechanism(fig, axes, study, float(study.shot.t[int(np.searchsorted(study.shot.x_dart, 0.42))]))
    fig.savefig(PREVIEW / "04_mechanism_late.png", dpi=120)
    plt.close(fig)
    slide_validation(study, PREVIEW / "05_validation.png")
    slide_sensitivity(study, PREVIEW / "09_sensitivity.png")
    fig, rows, ax_v = _materials_figure()
    t_end = max(s.t[-1] for _k, _d, s in study.cases)
    draw_materials(fig, rows, ax_v, study, t_end * 0.45)
    fig.savefig(PREVIEW / "06_materials_mid.png", dpi=120)
    draw_materials(fig, rows, ax_v, study, t_end)
    fig.savefig(PREVIEW / "07_materials_end.png", dpi=120)
    plt.close(fig)
    slide_close(study, PREVIEW / "08_close.png")
    print(f"wrote previews in {PREVIEW}")


def render_talk(study: Study):
    if shutil.which("ffmpeg") is None:
        raise SystemExit("ffmpeg is required to assemble the talk.")
    BUILD.mkdir(parents=True, exist_ok=True)
    PREVIEW.mkdir(parents=True, exist_ok=True)
    slide_title(study, PREVIEW / "01_title.png")
    slide_question(study, PREVIEW / "02_question.png")
    slide_validation(study, PREVIEW / "05_validation.png")
    slide_sensitivity(study, PREVIEW / "09_sensitivity.png")
    slide_close(study, PREVIEW / "08_close.png")
    _encode_still(PREVIEW / "01_title.png", 6, BUILD / "01_title.mp4")
    _encode_still(PREVIEW / "02_question.png", 11, BUILD / "02_question.mp4")
    _encode_still(PREVIEW / "05_validation.png", 12, BUILD / "05_validation.mp4")
    _encode_still(PREVIEW / "09_sensitivity.png", 11, BUILD / "09_sensitivity.mp4")
    _encode_still(PREVIEW / "08_close.png", 9, BUILD / "08_close.mp4")

    fig, *axes = _mechanism_figure()
    times = np.linspace(0.0, float(study.shot.t[-1]), 200)
    times = np.concatenate([times, np.repeat(times[-1], 24)])

    def mech_update(frame):
        draw_mechanism(fig, axes, study, float(frame))
        return []

    print("rendering mechanism")
    _save_animation(fig, mech_update, times, BUILD / "03_mechanism.mp4")

    fig, rows, ax_v = _materials_figure()
    t_end = max(s.t[-1] for _k, _d, s in study.cases)
    times = np.linspace(0.0, t_end, 150)
    times = np.concatenate([times, np.repeat(times[-1], 24)])

    def mat_update(frame):
        draw_materials(fig, rows, ax_v, study, float(frame))
        return []

    print("rendering materials")
    _save_animation(fig, mat_update, times, BUILD / "06_materials.mp4")

    listing = BUILD / "list.txt"
    listing.write_text(
        "\n".join(
            f"file '{(BUILD / name).name}'"
            for name in (
                "01_title.mp4",
                "02_question.mp4",
                "03_mechanism.mp4",
                "05_validation.mp4",
                "06_materials.mp4",
                "09_sensitivity.mp4",
                "08_close.mp4",
                "10_structure.mp4",
                "11_comparison.mp4",
            )
        )
        + "\n"
    )
    final = OUT / "conference_talk.mp4"
    subprocess.run(
        [
            "ffmpeg", "-y", "-loglevel", "error",
            "-f", "concat", "-safe", "0", "-i", str(listing),
            "-c", "copy",
            "-metadata", "title=Exit velocity of a pneumatic launcher",
            str(final),
        ],
        check=True,
        cwd=BUILD,
    )
    print(f"wrote {final}")


def main():
    study = Study()
    study.report()
    if "--frames" in sys.argv:
        render_frames(study)
        return
    render_talk(study)


if __name__ == "__main__":
    main()
