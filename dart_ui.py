"""Page for the constitutive darts.

Each material has its own prior-hit force. The curves, masses, and skirt
contact come from constitutive.py. The launcher is the calibrated one.
"""

from __future__ import annotations

import json
import math
import sys
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import numpy as np

from constitutive import elastomer, foam, polymer
from ia_model import Blaster, constitutive_dart, simulate

ROOT = Path(__file__).resolve().parent
PAGE = ROOT / "ui" / "index.html"
HOST = "127.0.0.1"
PORT = 8765
BARREL = 0.30
ORDER = ("rigid", "rubber", "foam")
MAKER = {"rigid": polymer, "rubber": elastomer, "foam": foam}

_CACHE: dict[tuple, dict] = {}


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
    solid = dart.solid
    key = (
        dart.name,
        round(dart.mass, 6),
        round(dart.prior_strain, 5),
        None if solid is None else (solid.kind, round(solid.phi, 4), round(solid.fresh_drag, 3)),
    )
    cached = _CACHE.get(key)
    if cached is not None:
        return cached
    shot = simulate(Blaster(spring_k=800.0, dart=dart), barrel_length=BARREL, t_end=0.08)
    packed = _pack(shot)
    _CACHE[key] = packed
    return packed


def _leak_mm(area: float) -> float:
    if area <= 0.0:
        return 0.0
    return 2000.0 * math.sqrt(area / math.pi)


def build_compare(hits: dict[str, float]) -> dict:
    """One constitutive dart per material. `hits` is the slow crush before the shot, in newtons."""
    rows = []
    for key in ORDER:
        solid = MAKER[key]()
        hit = min(40.0, max(0.0, hits[key]))
        dart = constitutive_dart(solid, hit_force=hit)
        residual = solid.permanent_strain(dart.prior_strain)
        friction, leak, _pressure = solid.skirt(residual)
        strain = [i / 60.0 for i in range(49)]
        rows.append(
            {
                "id": key,
                "name": solid.name,
                "kind": solid.kind,
                "hit_n": hit,
                "length_mm": solid.length * 1000.0,
                "mass_g": solid.mass * 1000.0,
                "modulus_mpa": solid.young / 1e6,
                "plateau_mpa": solid.plateau / 1e6,
                "peak_strain": dart.prior_strain,
                "permanent_strain": residual,
                "friction_n": friction,
                "leak_mm": _leak_mm(leak),
                "curve_strain": strain,
                "curve_stress": [solid.stress_qs(e) / 1e6 for e in strain],
                "fresh": _shot(constitutive_dart(solid, 0.0)),
                "shot": _shot(dart),
            }
        )
    return {"materials": rows, "barrel_cm": BARREL * 100.0}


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
            hits = {key: float(query.get(f"{key}_hit", ["0"])[0]) for key in ORDER}
            payload = build_compare(hits)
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
