"""Page for setting a dart's deformation and firing the deformed dart.

A material's range is the squash a 40 N hit produces, and it cannot exceed
60% of the dart length. The deformation factor scales that range. The current
deform is how much of the range is already used. Mass stays 1 g. The shot is
the calibrated launcher at 30 cm.

The extra drag and leak of a crushed dart are the same assignments as the
distorted-foam case: 4 mm of preset squash on the foam dart becomes 1.75 N,
a 2.2 mm equivalent leak, and a slightly softer spring.
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import numpy as np

from ia_model import MATERIALS, Blaster, simulate

ROOT = Path(__file__).resolve().parent
PAGE = ROOT / "ui" / "index.html"
HOST = "127.0.0.1"
PORT = 8765
BARREL = 0.30
REF_FORCE = 40.0
LENGTH_CAP = 0.6
ORDER = ("rigid", "rubber", "foam")
LABEL = {"rigid": "Rigid polymer", "rubber": "Elastomer", "foam": "PU foam"}

_CACHE: dict[tuple, dict] = {}


def max_squash(stiffness: float, length: float, factor: float) -> float:
    k = stiffness / factor
    return min(LENGTH_CAP * length, REF_FORCE / k)


def apply_deform(base, factor: float, rate: float):
    """Return the dart, its preset squash, and the hit force that squash equals."""
    factor = min(4.0, max(0.25, factor))
    rate = min(1.0, max(0.0, rate))
    reach = max_squash(base.stiffness, base.length, factor)
    squash = rate * reach
    soften = 1.0 - 0.2 * min(1.0, squash / 0.004)
    friction = base.friction * (1.0 + 0.25 * squash / 0.004)
    expansion = min(0.6, base.expansion * (1.0 + 0.5 * squash / 0.004))
    leak = min(0.0035, max(0.0, squash - 0.002) / 0.002 * 0.0022)
    dart = replace(
        base,
        name=base.name,
        stiffness=base.stiffness / factor * soften,
        friction=friction,
        expansion=expansion,
        leak_diameter=leak,
        preset_compression=squash,
    )
    hit = squash * (base.stiffness / factor)
    return dart, squash, reach, hit


def _pack(shot) -> dict:
    n = len(shot.t)
    count = min(160, n)
    idx = np.linspace(0, n - 1, count).astype(int)
    return {
        "exited": bool(shot.exited),
        "exit_speed": float(shot.exit_speed) if shot.exited else 0.0,
        "reached_cm": float(shot.x_dart[-1] * 100.0),
        "peak_squash_mm": float(np.max(shot.compression) * 1000.0),
        "peak_friction": float(np.max(shot.friction)),
        "t": [float(shot.t[i]) for i in idx],
        "x_cm": [float(shot.x_dart[i] * 100.0) for i in idx],
        "v": [float(shot.v_dart[i]) for i in idx],
        "squash_mm": [float(shot.compression[i] * 1000.0) for i in idx],
    }


def _shot(dart) -> dict:
    key = (
        round(dart.friction, 5),
        round(dart.expansion, 5),
        round(dart.leak_diameter, 6),
        round(dart.stiffness, 2),
        round(dart.preset_compression, 6),
    )
    cached = _CACHE.get(key)
    if cached is not None:
        return cached
    shot = simulate(Blaster(spring_k=800.0, dart=dart), barrel_length=BARREL, t_end=0.08)
    packed = _pack(shot)
    _CACHE[key] = packed
    return packed


def build_compare(settings: dict[str, tuple[float, float]]) -> dict:
    """One shot per material, each with its own factor and deform rate."""
    bore = Blaster().r_barrel * 2.0 * 1000.0
    rows = []
    for key in ORDER:
        factor, rate = settings[key]
        base = MATERIALS[key]
        dart, squash, reach, hit = apply_deform(base, factor, rate)
        fatten = 1.0 + (2.0 * squash / base.length if base.length else 0.0)
        rows.append(
            {
                "id": key,
                "name": LABEL[key],
                "factor": factor,
                "rate": rate,
                "length_mm": base.length * 1000.0,
                "squash_mm": squash * 1000.0,
                "max_squash_mm": reach * 1000.0,
                "hit_force_n": hit,
                "diameter_mm": bore * fatten,
                "friction_n": dart.friction,
                "leak_mm": dart.leak_diameter * 1000.0,
                "fresh": _shot(replace(base, preset_compression=0.0, leak_diameter=0.0)),
                "shot": _shot(dart),
            }
        )
    return {
        "materials": rows,
        "bore_mm": bore,
        "barrel_cm": BARREL * 100.0,
    }


class Handler(BaseHTTPRequestHandler):
    def log_message(self, fmt: str, *args) -> None:
        return

    def _send(self, code: int, body: bytes, content_type: str) -> None:
        self.send_response(code)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self) -> None:
        parsed = urlparse(self.path)
        if parsed.path in ("/", "/index.html"):
            self._send(200, PAGE.read_bytes(), "text/html; charset=utf-8")
            return
        if parsed.path != "/api/compare":
            self._send(404, b"not found", "text/plain")
            return
        query = parse_qs(parsed.query)
        try:
            settings = {}
            for key in ORDER:
                settings[key] = (
                    float(query.get(f"{key}_factor", ["1"])[0]),
                    float(query.get(f"{key}_rate", ["0.25"])[0]),
                )
            payload = build_compare(settings)
        except (ValueError, KeyError) as exc:
            self._send(400, str(exc).encode(), "text/plain")
            return
        self._send(200, json.dumps(payload).encode(), "application/json")


def main() -> None:
    port = int(sys.argv[1]) if len(sys.argv) > 1 else PORT
    server = ThreadingHTTPServer((HOST, port), Handler)
    print(f"dart deformation ui at http://{HOST}:{port}", flush=True)
    server.serve_forever()


if __name__ == "__main__":
    main()
