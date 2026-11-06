"""Two slides on the projectile structure, appended to the conference talk.

The selected dart is the lightest candidate that keeps the center of mass ahead
of the center of pressure and stores more crush energy than 1.25 times the
muzzle kinetic energy. Densities and crush stresses are representative.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

from ia_model import Blaster, simulate
from projectile_design import (
    AREA,
    R,
    SIGMA_YIELD,
    concepts,
    launch_stress,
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
SOFT = "#e7c8a0"
FIRM = "#c4843c"
SKIRT = "#0f766e"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 12,
        "text.color": INK,
        "figure.facecolor": BG,
        "savefig.facecolor": BG,
    }
)


def _kicker(fig, section: str, claim: str):
    fig.text(0.055, 0.945, section.upper(), fontsize=11, color=BLUE)
    fig.text(0.055, 0.885, claim, fontsize=20, color=INK)
    fig.add_artist(plt.Line2D([0.055, 0.945], [0.855, 0.855], transform=fig.transFigure, color=RULE, lw=0.9))


def _footer(fig, text: str):
    fig.text(0.055, 0.028, text, fontsize=10, color=MUTED)


def _slide_structure(path: Path, chosen):
    fig = plt.figure(figsize=(16, 9), dpi=120)
    _kicker(fig, "Projectile structure", "A crushable nose carries the mass. The tail is only a wall.")
    fig.text(
        0.055, 0.805,
        "Lower mass raises exit speed. The center of mass has to stay ahead of the center of pressure.\n"
        "The foam has to use up the kinetic energy before the polypropylene can touch the target.",
        fontsize=14, color=INK, linespacing=1.45,
    )

    length = chosen.length * 1000
    radius = R * 1000
    ax = fig.add_axes([0.05, 0.30, 0.56, 0.46])
    ax.set_xlim(-2, length + 6)
    ax.set_ylim(-radius - 6, radius + 12)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_facecolor(BG)

    x = 0.0
    zones = [
        (chosen.soft * 1000, SOFT, True),
        (chosen.firm * 1000, FIRM, True),
        (chosen.bulk * 1000, BLUE, True),
        (chosen.tail * 1000, BLUE, False),
        (chosen.skirt * 1000, SKIRT, False),
    ]
    for width, color, solid in zones:
        if solid:
            ax.add_patch(Rectangle((x, -radius), width, 2 * radius, facecolor=color, edgecolor=INK, lw=0.6, zorder=2))
        else:
            wall = 0.7  # drawn thicker than 0.45 mm so the wall reads on the slide
            ax.add_patch(Rectangle((x, radius - wall), width, wall, facecolor=color, edgecolor=INK, lw=0.4, zorder=2))
            ax.add_patch(Rectangle((x, -radius), width, wall, facecolor=color, edgecolor=INK, lw=0.4, zorder=2))
            ax.add_patch(Rectangle((x, -radius), width, 2 * radius, facecolor="none", edgecolor=INK, lw=0.6, zorder=3))
        x += width

    def marker(x_mm, text, color, lift):
        ax.plot([x_mm, x_mm], [radius + 0.3, radius + lift], color=color, lw=1.1, zorder=4)
        ax.plot(x_mm, radius + lift, "o", color=color, ms=4, zorder=4)
        ax.text(x_mm, radius + lift + 0.5, text, ha="center", va="bottom", fontsize=10, color=color)

    # The two centers are about 2 mm apart, so the labels sit at different heights.
    marker(chosen.x_cm * 1000, "mass", RUST, 3.4)
    marker(chosen.x_cp * 1000, "pressure", BLUE, 6.6)

    labels = [
        (chosen.soft * 500, "soft foam"),
        (chosen.soft * 1000 + chosen.firm * 500, "firm foam"),
        (chosen.soft * 1000 + chosen.firm * 1000 + chosen.bulk * 500, "bulkhead"),
        (chosen.length * 1000 - chosen.skirt * 1000 - chosen.tail * 500, "thin wall"),
    ]
    for xpos, text in labels:
        ax.text(xpos, -radius - 1.6, text, ha="center", va="top", fontsize=9, color=MUTED)

    facts = [
        (f"{chosen.mass * 1000:.2f} g", "one third of a solid polymer"),
        (f"{chosen.exit_speed:.0f} m/s", "exit speed at 30 cm"),
        (f"{chosen.margin_cal:.2f} cal", "mass ahead of the pressure center"),
        (f"{chosen.crush_energy:.1f} J", f"foam capacity, against {chosen.kinetic:.1f} J"),
        (f"{chosen.firm_force:.0f} N", f"firm-foam crush, after a {chosen.soft_force:.0f} N tip"),
    ]
    for i, (big, small) in enumerate(facts):
        y = 0.76 - i * 0.09
        fig.text(0.66, y, big, fontsize=18, color=INK)
        fig.text(0.66, y - 0.032, small, fontsize=11, color=MUTED)

    _footer(
        fig,
        "Section is to scale along the length. The wall is drawn thicker than its 0.45 mm. "
        f"At a 20 N launch load the wall sees {launch_stress(chosen) / 1e6:.1f} MPa; polypropylene yields near 30 MPa.",
    )
    fig.savefig(path, dpi=120)
    plt.close(fig)


def _slide_comparison(path: Path, rows):
    fig = plt.figure(figsize=(16, 9), dpi=120)
    _kicker(fig, "Three architectures", "The lightest shell is the fastest, and it lets the rigid wall arrive.")
    solid, shell, chosen = rows
    cards = [
        (solid, "Neutral balance, hard face", False),
        (shell, "Too little foam in front of the wall", False),
        (chosen, "Mass forward, foam absorbs the hit", True),
    ]
    for i, (design, verdict, ok) in enumerate(cards):
        x = 0.055 + i * 0.31
        fig.add_artist(
            FancyBboxPatch(
                (x, 0.16), 0.285, 0.64,
                boxstyle="round,pad=0.012,rounding_size=0.008",
                transform=fig.transFigure,
                facecolor="#fff",
                edgecolor=BLUE if ok else RULE,
                lw=1.4 if ok else 0.8,
            )
        )
        fig.text(x + 0.02, 0.74, design.name, fontsize=15, color=INK)
        lines = [
            (f"{design.mass * 1000:.2f} g", "mass"),
            (f"{design.exit_speed:.0f} m/s", "exit speed at 30 cm"),
            (f"{design.margin_cal:.2f} cal", "static margin"),
            (f"{design.crush_energy:.2f} J", f"crush capacity, need {1.25 * design.kinetic:.2f} J"),
        ]
        for j, (big, small) in enumerate(lines):
            y = 0.64 - j * 0.11
            fig.text(x + 0.02, y, big, fontsize=18, color=INK)
            fig.text(x + 0.02, y - 0.030, small, fontsize=11, color=MUTED)
        fig.text(x + 0.02, 0.20, verdict, fontsize=12, color=BLUE if ok else RUST)

    _footer(
        fig,
        "Same calibrated launcher, 30 cm barrel, 0.70 N skirt friction on the two shells. "
        "A solid face on this bore loads near "
        f"{SIGMA_YIELD * AREA:.0f} N. The firm foam loads at {chosen.firm_force:.0f} N and stops first.",
    )
    fig.savefig(path, dpi=120)
    plt.close(fig)


def _encode(png: Path, seconds: float, mp4: Path):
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


def assemble():
    rows = concepts()
    chosen = rows[2]
    PREVIEW.mkdir(parents=True, exist_ok=True)
    BUILD.mkdir(parents=True, exist_ok=True)
    _slide_structure(PREVIEW / "10_structure.png", chosen)
    _slide_comparison(PREVIEW / "11_comparison.png", rows)
    _encode(PREVIEW / "10_structure.png", 14, BUILD / "10_structure.mp4")
    _encode(PREVIEW / "11_comparison.png", 13, BUILD / "11_comparison.mp4")
    names = [
        "01_title.mp4",
        "02_question.mp4",
        "03_mechanism.mp4",
        "05_validation.mp4",
        "06_materials.mp4",
        "09_sensitivity.mp4",
        "08_close.mp4",
        "10_structure.mp4",
        "11_comparison.mp4",
    ]
    listing = BUILD / "list.txt"
    listing.write_text("".join(f"file '{name}'\n" for name in names))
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
    ia = simulate(Blaster(spring_k=800.0), barrel_length=0.30, t_end=0.08)
    print(f"foam reference {ia.exit_speed:.1f} m/s")
    print(f"wrote {final}")


if __name__ == "__main__":
    assemble()
