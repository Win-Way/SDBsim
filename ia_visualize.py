"""Animations for the barrel-length Physics IA.

Run:  python ia_visualize.py
      python ia_visualize.py --show

Writes slow-motion videos and stills to outputs/. The first clip shows why a
longer barrel stops helping once the pressure force falls below friction. The
second shows a squashed foam dart losing speed against stiffer materials.
"""

from __future__ import annotations

import math
import sys
import textwrap
from pathlib import Path

if "--show" not in sys.argv:
    import matplotlib

    matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FFMpegWriter, FuncAnimation, PillowWriter
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Polygon, Rectangle

from ia_model import (
    IA_BARREL_CM,
    IA_SPEED,
    IA_SPEED_UNCERTAINTY,
    MATERIALS,
    Blaster,
    simulate,
)

OUT = Path(__file__).resolve().parent / "outputs"
PATM = 101325.0
PRESSURE_NORM = TwoSlopeNorm(vmin=70e3, vcenter=PATM, vmax=300e3)
PRESSURE_CMAP = plt.get_cmap("coolwarm")

plt.rcParams.update(
    {
        "font.size": 11,
        "axes.titlesize": 12,
        "axes.labelsize": 11,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": "#1c1c1c",
        "axes.labelcolor": "#1c1c1c",
        "xtick.color": "#1c1c1c",
        "ytick.color": "#1c1c1c",
    }
)


def _sample(shot, time: float) -> dict:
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


def _pressure_color(pressure: float) -> tuple:
    return PRESSURE_CMAP(PRESSURE_NORM(pressure))


def _spring(ax, x0, x1, y, amplitude, color="#5c6770"):
    if x1 - x0 < 0.4:
        ax.plot([x0, x1], [y, y], color=color, lw=2)
        return
    xs = np.linspace(x0, x1, 80)
    coils = 7 * 2 * math.pi
    ys = y + amplitude * np.sin((xs - x0) / (x1 - x0) * coils)
    ax.plot(xs, ys, color=color, lw=1.6, solid_capstyle="round")


def _dart_patch(x_rear_cm, rest_cm, compression_cm, half_h, color):
    length = max(rest_cm - compression_cm, 0.45 * rest_cm)
    scale = math.sqrt(rest_cm / length)
    h = min(half_h * scale, half_h * 1.55)
    tip = min(0.9, 0.28 * length)
    body = max(length - tip, 0.4)
    return Polygon(
        [
            (x_rear_cm, -h * 0.72),
            (x_rear_cm + body, -h),
            (x_rear_cm + length, 0.0),
            (x_rear_cm + body, h),
            (x_rear_cm, h * 0.72),
        ],
        closed=True,
        facecolor=color,
        edgecolor="#3d2914",
        linewidth=0.8,
        zorder=4,
    )


def _status(sample, blaster, peak_x) -> tuple[str, str]:
    area = blaster.area_barrel
    force = (sample["p_barrel"] - PATM) * area
    friction = sample["friction"]
    speed = sample["v_dart"]
    x = sample["x_dart"]
    if x < 0.008 and speed < 2:
        return (
            "The plunger is starting to move. The dart waits until the pressure force exceeds friction.",
            "#1b4332",
        )
    if x < peak_x - 0.008 and force > friction:
        return (
            f"Pressure force {force:.1f} N beats friction {friction:.1f} N, so the dart is speeding up. A longer barrel still helps.",
            "#1b4332",
        )
    if abs(x - peak_x) <= 0.012:
        return (
            f"Pressure force has fallen to {force:.1f} N, matching friction. Fastest point: {speed:.0f} m/s. This is the best muzzle.",
            "#1b4332",
        )
    if speed > 0.4 and sample["p_barrel"] < PATM:
        return (
            f"Pressure is below the atmosphere, so the air pulls the dart backward. Speed is {speed:.0f} m/s and still falling.",
            "#9b2226",
        )
    if speed > 0.4:
        return (
            f"Pressure force is {force:.1f} N, below friction of {friction:.1f} N. The dart is slowing, so a longer barrel exits slower.",
            "#9b2226",
        )
    return (
        "The dart has stopped in the barrel. A muzzle past this point does not raise the exit speed.",
        "#9b2226",
    )


class BarrelFilm:
    def __init__(self):
        self.blaster = Blaster()
        self.shot = simulate(self.blaster, barrel_length=0.62, t_end=0.05)
        self.peak_i = int(np.argmax(self.shot.v_dart))
        self.peak_x = float(self.shot.x_dart[self.peak_i])
        self.peak_v = float(self.shot.v_dart[self.peak_i])
        self.x_cm = self.shot.x_dart * 100
        self.v = self.shot.v_dart
        self.force = (self.shot.p_barrel - PATM) * self.blaster.area_barrel
        self.friction = self.shot.friction

    def _new_figure(self):
        fig = plt.figure(figsize=(13.2, 7.7))
        grid = fig.add_gridspec(
            2, 2, height_ratios=[1.22, 1.0], hspace=0.42, wspace=0.26,
            left=0.07, right=0.98, top=0.84, bottom=0.16,
        )
        ax_s = fig.add_subplot(grid[0, :])
        ax_v = fig.add_subplot(grid[1, 0])
        ax_f = fig.add_subplot(grid[1, 1])
        fig.suptitle(
            "A longer barrel raises exit speed only while the dart is still speeding up",
            fontsize=15,
            y=0.975,
        )
        fig.text(
            0.07, 0.045,
            "Green: pressure force beats the measured 1.4 N of friction, so speed rises.    Red: friction wins, so a longer barrel exits slower.",
            fontsize=7.5, color="#4a5568",
        )
        fig.text(
            0.07, 0.018,
            "From the lab: plunger radius 1.5 cm, stroke 5.0 cm, barrel radius 0.64 cm, dart mass 1 g, friction 1.4 N. The spring (800 N/m, 35 mm preload) was not measured.",
            fontsize=7.5, color="#4a5568",
        )
        return fig, ax_s, ax_v, ax_f

    def draw(self, fig, ax_s, ax_v, ax_f, time: float):
        ax_s.cla()
        ax_v.cla()
        ax_f.cla()
        sample = _sample(self.shot, time)
        b = self.blaster
        stroke_cm = b.stroke * 100
        tube_cm = b.tube_length * 100
        front = -tube_cm
        back = -(tube_cm + stroke_cm)
        head = back + sample["x_plunger"] * 100
        barrel_h = 0.46
        plunger_h = 0.78
        x_dart_cm = sample["x_dart"] * 100

        ax_s.set_xlim(-12.5, 64)
        ax_s.set_ylim(-1.45, 1.85)
        ax_s.set_yticks([])
        ax_s.set_xlabel("Distance along the blaster (cm). Vertical size is exaggerated.")
        ax_s.axvspan(0, self.peak_x * 100, color="#e7f6ec", zorder=0)
        ax_s.axvspan(self.peak_x * 100, 62, color="#fdecea", zorder=0)

        # Plunger body and the air still inside it.
        ax_s.add_patch(Rectangle((back, -plunger_h), stroke_cm, 2 * plunger_h,
                                 facecolor="#eef1f4", edgecolor="#5c6770", lw=1.2, zorder=1))
        if front - head > 0.05:
            ax_s.add_patch(Rectangle((head, -plunger_h + 0.06), front - head, 2 * plunger_h - 0.12,
                                     facecolor=_pressure_color(sample["p_plunger"]), edgecolor="none", zorder=2))
        ax_s.add_patch(Rectangle((head - 0.55, -plunger_h + 0.08), 0.7, 2 * plunger_h - 0.16,
                                 facecolor="#6c757d", edgecolor="#343a40", lw=0.6, zorder=3))
        _spring(ax_s, back - 3.2, head - 0.55, 0.0, 0.28)
        ax_s.add_patch(Rectangle((front, -barrel_h * 0.55), tube_cm, barrel_h * 1.1,
                                 facecolor=_pressure_color(sample["p_plunger"]),
                                 edgecolor="#5c6770", lw=1.0, zorder=2))

        # Barrel, air column, dart.
        ax_s.add_patch(Rectangle((0, -barrel_h), 60, 2 * barrel_h,
                                 facecolor="#f4f6f8", edgecolor="#5c6770", lw=1.3, zorder=1))
        if x_dart_cm > 0.05:
            ax_s.add_patch(Rectangle((0, -barrel_h + 0.05), min(x_dart_cm, 60), 2 * barrel_h - 0.1,
                                     facecolor=_pressure_color(sample["p_barrel"]), edgecolor="none", zorder=2))
        ax_s.add_patch(_dart_patch(x_dart_cm, b.dart.length * 100, sample["compression"] * 100, 0.34, b.dart.color))

        for length in IA_BARREL_CM:
            ax_s.plot([length, length], [-barrel_h - 0.08, barrel_h + 0.08], color="#8d99ae", lw=0.7, ls="--", zorder=3)
            ax_s.text(length, -0.78, f"{length:g} cm", ha="center", va="top", fontsize=7.5, color="#4a5568")
        peak_cm = self.peak_x * 100
        ax_s.plot([peak_cm, peak_cm], [-0.7, barrel_h + 0.15], color="#2d6a4f", lw=1.3, zorder=3)
        ax_s.text(peak_cm - 0.7, barrel_h + 0.28, "fastest exit", ha="right", va="bottom", fontsize=8, color="#2d6a4f")

        scale = 0.42
        y_arrow = 1.15
        f_pg = (sample["p_barrel"] - PATM) * b.area_barrel
        f_k = sample["friction"]
        ax_s.annotate(
            "", xy=(x_dart_cm + max(min(f_pg, 8), -6) * scale, y_arrow),
            xytext=(x_dart_cm, y_arrow),
            arrowprops=dict(arrowstyle="-|>", color="#1d4e89", lw=1.8),
        )
        ax_s.annotate(
            "", xy=(x_dart_cm - min(f_k, 6) * scale, y_arrow - 0.22),
            xytext=(x_dart_cm, y_arrow - 0.22),
            arrowprops=dict(arrowstyle="-|>", color="#b85c38", lw=1.8),
        )
        ax_s.add_patch(Rectangle((44.5, 1.48), 1.1, 0.24, facecolor=_pressure_color(220e3), edgecolor="#5c6770", lw=0.4))
        ax_s.text(46.0, 1.60, "high pressure", fontsize=7.5, color="#4a5568", va="center")
        ax_s.add_patch(Rectangle((54.5, 1.48), 1.1, 0.24, facecolor=_pressure_color(70e3), edgecolor="#5c6770", lw=0.4))
        ax_s.text(56.0, 1.60, "below atmosphere", fontsize=7.5, color="#4a5568", va="center")
        ax_s.text(head, plunger_h + 0.12, "plunger", ha="center", fontsize=8, color="#4a5568")
        seated = sample["x_plunger"] >= b.stroke - 0.001
        ax_s.text(
            -12.2, 1.55,
            f"pressure {f_pg:+.1f} N\nfriction {f_k:.1f} N\n{'plunger seated' if seated else 'plunger still moving'}",
            fontsize=8, color="#1c1c1c", va="top", linespacing=1.35,
        )
        ax_s.text(
            62, -1.25, f"{sample['t']*1000:.1f} ms   {sample['v_dart']:.0f} m/s   slowed ~400×",
            ha="right", va="bottom", fontsize=8, color="#4a5568",
        )

        message, color = _status(sample, b, self.peak_x)
        ax_s.set_title(textwrap.fill(message, 108), loc="left", fontsize=10.5, color=color, pad=8)

        peak_cm = self.peak_x * 100
        ax_v.axvspan(0, peak_cm, color="#e7f6ec", zorder=0)
        ax_v.axvspan(peak_cm, 62, color="#fdecea", zorder=0)
        ax_v.plot(self.x_cm, self.v, color="#1d4e89", lw=2.0, label="Simulation", zorder=3)
        ax_v.errorbar(
            IA_BARREL_CM, IA_SPEED, yerr=IA_SPEED_UNCERTAINTY,
            fmt="o", color="#c44900", ms=5, lw=1, capsize=3, label="Measured average", zorder=4,
        )
        ax_v.axvline(x_dart_cm, color="#1c1c1c", lw=1.0, ls=":")
        ax_v.plot([x_dart_cm], [sample["v_dart"]], "o", color="#1c1c1c", ms=7, zorder=5)
        ax_v.plot([peak_cm], [self.peak_v], "o", color="#2d6a4f", ms=6, zorder=5)
        ax_v.annotate(
            f"fastest, {self.peak_v:.0f} m/s",
            xy=(peak_cm, self.peak_v), xytext=(4, 18),
            fontsize=8, color="#2d6a4f",
            arrowprops=dict(arrowstyle="-", color="#2d6a4f", lw=0.8),
        )
        ax_v.annotate(
            "measured max",
            xy=(30, 65), xytext=(36, 74),
            fontsize=8, color="#c44900",
            arrowprops=dict(arrowstyle="-", color="#c44900", lw=0.8),
        )
        ax_v.set_xlim(0, 60)
        ax_v.set_ylim(0, 85)
        ax_v.set_xlabel("Barrel length (cm)")
        ax_v.set_ylabel("Exit speed (m/s)")
        ax_v.set_title("Exit speed if the muzzle is here", loc="left")
        ax_v.grid(True, color="#e6e6e6", zorder=0)
        ax_v.legend(
            handles=[
                Line2D([0], [0], color="#1d4e89", lw=2, label="Simulation"),
                Line2D([0], [0], marker="o", color="#c44900", lw=0, label="Measured ±4 m/s"),
            ],
            frameon=False, fontsize=8, loc="upper left",
        )

        ax_f.axvspan(0, peak_cm, color="#e7f6ec", zorder=0)
        ax_f.axvspan(peak_cm, 62, color="#fdecea", zorder=0)
        ax_f.plot(self.x_cm, self.force, color="#1d4e89", lw=2.0, label="Pressure-gradient force")
        ax_f.plot(self.x_cm, self.friction, color="#b85c38", lw=2.0, label="Kinetic friction")
        ax_f.axhline(0, color="#adb5bd", lw=0.8)
        ax_f.axvline(x_dart_cm, color="#1c1c1c", lw=1.0, ls=":")
        ax_f.plot([x_dart_cm], [f_pg], "o", color="#1d4e89", ms=6, zorder=5)
        ax_f.set_xlim(0, 60)
        ax_f.set_ylim(-8, 22)
        ax_f.set_xlabel("Distance down the barrel (cm)")
        ax_f.set_ylabel("Force on the dart (N)")
        ax_f.set_title("The dart slows once friction wins", loc="left")
        ax_f.grid(True, color="#e6e6e6")
        ax_f.legend(frameon=False, fontsize=8, loc="upper right")

    def still(self, time: float, path: Path):
        fig, ax_s, ax_v, ax_f = self._new_figure()
        self.draw(fig, ax_s, ax_v, ax_f, time)
        fig.savefig(path, dpi=130)
        plt.close(fig)

    def animation(self):
        fig, ax_s, ax_v, ax_f = self._new_figure()
        times = np.linspace(0.0, float(self.shot.t[-1]), 160)
        times = np.concatenate([times, np.repeat(times[-1], 16)])

        def update(frame):
            self.draw(fig, ax_s, ax_v, ax_f, float(frame))
            return []

        return FuncAnimation(fig, update, frames=times, blit=False), fig


def _coast(shot, time: float, barrel_length: float) -> dict:
    if time <= shot.t[-1]:
        return _sample(shot, time)
    last = _sample(shot, shot.t[-1])
    dt = time - shot.t[-1]
    last["t"] = time
    if shot.exited:
        last["x_dart"] = barrel_length + last["v_dart"] * dt
        last["p_barrel"] = PATM
    return last


class MaterialFilm:
    def __init__(self):
        self.blaster = Blaster()
        self.barrel = 0.30
        self.order = ["rigid", "rubber", "foam", "distorted"]
        self.shots = []
        for key in self.order:
            dart = MATERIALS[key]
            shot = simulate(Blaster(dart=dart), barrel_length=self.barrel, t_end=0.06)
            self.shots.append((dart, shot))
        self.t_end = max(s.t[-1] for _, s in self.shots) + 0.006

    def _new_figure(self):
        fig = plt.figure(figsize=(13.2, 7.7))
        grid = fig.add_gridspec(
            4, 2, height_ratios=[1, 1, 1, 1.15], width_ratios=[1.35, 1],
            hspace=0.55, wspace=0.28, left=0.08, right=0.98, top=0.86, bottom=0.10,
        )
        rows = [fig.add_subplot(grid[i, 0]) for i in range(4)]
        ax_v = fig.add_subplot(grid[:, 1])
        fig.suptitle(
            "A distorted foam dart exits slower than a dart that keeps its shape",
            fontsize=15, y=0.965,
        )
        fig.text(
            0.08, 0.018,
            "Squash widens the foam against the barrel, so friction rises. A distorted dart starts oval, drags more, and leaks air. "
            "Stiffness and leak size are estimates. The 1.4 N pristine-foam friction is the measured value.",
            fontsize=7.5, color="#4a5568",
        )
        return fig, rows, ax_v

    def draw(self, fig, rows, ax_v, time: float):
        for ax in rows:
            ax.cla()
        ax_v.cla()
        barrel_cm = self.barrel * 100
        notes = {
            "Rigid plastic": "No squash, low drag",
            "Rubber": "Stiff, small drag increase",
            "Pristine foam": "Squashes and fattens, so drag rises",
            "Distorted foam": "Already oval: more drag, and air leaks past",
        }
        for ax, (dart, shot) in zip(rows, self.shots):
            sample = _coast(shot, time, self.barrel)
            h = 0.42
            ax.set_xlim(-1, 46)
            ax.set_ylim(-1.05, 1.25)
            ax.set_yticks([])
            ax.add_patch(Rectangle((0, -h), barrel_cm, 2 * h, facecolor="#f4f6f8",
                                   edgecolor="#5c6770", lw=1.1, zorder=1))
            x_cm = sample["x_dart"] * 100
            if shot.exited and time >= shot.t[-1]:
                x_cm = barrel_cm + 2.2
            if 0.2 < x_cm < barrel_cm:
                ax.add_patch(Rectangle((0, -h + 0.05), x_cm, 2 * h - 0.1,
                                       facecolor=_pressure_color(sample["p_barrel"]),
                                       edgecolor="none", zorder=2))
            ax.add_patch(_dart_patch(x_cm, dart.length * 100, sample["compression"] * 100, 0.30, dart.color))
            length_now = max(dart.length - sample["compression"], 0.45 * dart.length) * 1000
            leaked = dart.leak_diameter > 0 and sample["p_barrel"] > PATM + 2000 and x_cm < barrel_cm
            if leaked:
                for dy, dx in ((0.55, 0.4), (0.72, 1.1), (0.48, 1.7)):
                    ax.add_patch(Circle((x_cm - dx, h * 0.2 + dy), 0.18, facecolor="#90c2e7", edgecolor="none", zorder=5))
            ax.plot([barrel_cm, barrel_cm], [-h - 0.15, h + 0.15], color="#1c1c1c", lw=1.0)
            state = "left the barrel" if x_cm >= barrel_cm else "in the barrel"
            ax.set_title(
                f"{dart.name}   {sample['v_dart']:.0f} m/s   {length_now:.0f} mm long   {state}",
                loc="left", fontsize=10, color=dart.color, pad=2,
            )
            ax.text(0.0, -0.95, notes[dart.name], fontsize=8, color="#4a5568")
            ax.tick_params(axis="x", labelsize=8)
        rows[-1].set_xlabel("Distance down the 30 cm barrel (cm)")

        for dart, shot in self.shots:
            ax_v.plot(shot.x_dart * 100, shot.v_dart, color=dart.color, lw=2.0, label=dart.name)
            sample = _coast(shot, time, self.barrel)
            x_mark = sample["x_dart"] * 100
            if shot.exited and time >= shot.t[-1]:
                x_mark = self.barrel * 100
            ax_v.plot([x_mark], [sample["v_dart"]], "o", color=dart.color, ms=7)
        ax_v.axvline(barrel_cm, color="#1c1c1c", lw=1.0, ls="--")
        ax_v.text(barrel_cm - 0.4, 2.5, "muzzle", ha="right", fontsize=8, color="#4a5568")
        ax_v.set_xlim(0, 40)
        ax_v.set_ylim(0, 80)
        ax_v.set_xlabel("Distance (cm)")
        ax_v.set_ylabel("Speed (m/s)")
        ax_v.set_title("Same spring, same 30 cm barrel", loc="left")
        ax_v.grid(True, color="#e6e6e6")
        ax_v.legend(frameon=False, fontsize=8, loc="upper right")

    def still(self, time: float, path: Path):
        fig, rows, ax_v = self._new_figure()
        self.draw(fig, rows, ax_v, time)
        fig.savefig(path, dpi=130)
        plt.close(fig)

    def animation(self):
        fig, rows, ax_v = self._new_figure()
        times = np.linspace(0.0, self.t_end, 150)
        times = np.concatenate([times, np.repeat(times[-1], 16)])

        def update(frame):
            self.draw(fig, rows, ax_v, float(frame))
            return []

        return FuncAnimation(fig, update, frames=times, blit=False), fig


def _save(anim, fig, stem: str):
    mp4 = OUT / f"{stem}.mp4"
    gif = OUT / f"{stem}.gif"
    anim.save(mp4, writer=FFMpegWriter(fps=20, bitrate=5000, extra_args=["-pix_fmt", "yuv420p"]), dpi=110)
    anim.save(gif, writer=PillowWriter(fps=12), dpi=80)
    plt.close(fig)
    print(f"wrote {mp4}")
    print(f"wrote {gif}")


def main():
    OUT.mkdir(exist_ok=True)
    show = "--show" in sys.argv
    stills_only = "--stills" in sys.argv

    barrel = BarrelFilm()
    print(
        f"peak exit {barrel.peak_v:.1f} m/s at {barrel.peak_x*100:.1f} cm, "
        f"shot ends at {barrel.shot.x_dart[-1]*100:.1f} cm"
    )
    peak_t = float(barrel.shot.t[barrel.peak_i])
    late = float(barrel.shot.t[int(np.searchsorted(barrel.shot.x_dart, 0.42))])
    barrel.still(peak_t, OUT / "barrel_at_peak.png")
    barrel.still(late, OUT / "barrel_past_peak.png")
    barrel.still(float(barrel.shot.t[-1]), OUT / "barrel_stopped.png")
    print("wrote barrel stills")

    materials = MaterialFilm()
    for dart, shot in materials.shots:
        print(f"{dart.name:16} {shot.exit_speed:5.1f} m/s  squash {shot.compression.max()*1000:4.1f} mm")
    materials.still(materials.t_end * 0.45, OUT / "materials_mid.png")
    materials.still(max(s.t[-1] for _, s in materials.shots), OUT / "materials_end.png")
    print("wrote material stills")

    if stills_only:
        return

    anim, fig = barrel.animation()
    if show:
        plt.show()
    _save(anim, fig, "barrel_length")

    anim, fig = materials.animation()
    if show:
        plt.show()
    _save(anim, fig, "dart_materials")


if __name__ == "__main__":
    main()
