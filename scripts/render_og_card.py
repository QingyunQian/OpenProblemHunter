#!/usr/bin/env python3
"""Render docs/og-card.png (1200x630 PNG) from scripts/og_card_template.html.

Uses Python 3 standard library plus a local headless Chrome/Chromium binary.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
TEMPLATE_PATH = REPO_ROOT / "scripts/og_card_template.html"
DEFAULT_OUT = REPO_ROOT / "docs/og-card.png"

CHROME_CANDIDATES = (
    "google-chrome",
    "google-chrome-stable",
    "chromium",
    "chromium-browser",
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
)


def find_chrome() -> str:
    env_bin = os.environ.get("CHROME_BIN")
    if env_bin and Path(env_bin).is_file():
        return env_bin
    for cand in CHROME_CANDIDATES:
        if cand.startswith("/"):
            if Path(cand).is_file():
                return cand
        else:
            found = shutil.which(cand)
            if found:
                return found
    raise RuntimeError(
        "No Chrome/Chromium binary found (checked CHROME_BIN and standard paths)."
    )


def load_stats() -> dict[str, int]:
    raw_data = (REPO_ROOT / "docs/data.js").read_text(encoding="utf-8")
    m = re.search(r"window\.RESULTS\s*=\s*(\{.*\})\s*;?\s*$", raw_data, re.S)
    if not m:
        raise RuntimeError("Could not parse window.RESULTS from docs/data.js")
    data = json.loads(m.group(1))

    html = (REPO_ROOT / "docs/index.html").read_text(encoding="utf-8")
    mc = re.search(r"a collection of ([\d,]+) open physics problems\.", html)
    if not mc:
        raise RuntimeError("Could not parse catalog count from docs/index.html")
    catalog = int(mc.group(1).replace(",", ""))

    return {
        "catalog": catalog,
        "accepted": int(data["total"]),
        "grade_a": int(data["gradeA"]),
        "problems": int(data["problems"]),
        "fields": len(data["fields"]),
    }


def verify_png_dimensions(png_path: Path, expected_w: int = 1200, expected_h: int = 630) -> None:
    data = png_path.read_bytes()
    if len(data) < 24 or data[:8] != b"\x89PNG\r\n\x1a\n" or data[12:16] != b"IHDR":
        raise RuntimeError(f"{png_path} is not a valid PNG file")
    width, height = struct.unpack(">II", data[16:24])
    if (width, height) != (expected_w, expected_h):
        raise RuntimeError(
            f"{png_path} has dimensions {width}x{height}, expected {expected_w}x{expected_h}"
        )


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT, help="Output PNG path.")
    parser.add_argument("--catalog", type=int, default=None)
    parser.add_argument("--accepted", type=int, default=None)
    parser.add_argument("--grade-a", type=int, default=None)
    parser.add_argument("--problems", type=int, default=None)
    parser.add_argument("--fields", type=int, default=None)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    stats = load_stats()
    for key in ("catalog", "accepted", "grade_a", "problems", "fields"):
        val = getattr(args, key)
        if val is not None:
            stats[key] = val

    template = TEMPLATE_PATH.read_text(encoding="utf-8")
    replacements = {
        "{{CATALOG}}": f"{stats['catalog']:,}",
        "{{ACCEPTED}}": f"{stats['accepted']:,}",
        "{{GRADE_A}}": f"{stats['grade_a']:,}",
        "{{PROBLEMS}}": f"{stats['problems']:,}",
        "{{FIELDS}}": f"{stats['fields']:,}",
    }
    html = template
    for token, val in replacements.items():
        if token not in html:
            raise RuntimeError(f"Template missing placeholder {token}")
        html = html.replace(token, val)

    chrome = find_chrome()
    out_path = args.out.resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="oph-og-") as tmpdir:
        tmp_html = Path(tmpdir) / "og_card.html"
        tmp_html.write_text(html, encoding="utf-8")
        cmd = [
            chrome,
            "--headless=new",
            "--disable-gpu",
            "--no-sandbox",
            "--window-size=1200,630",
            "--force-device-scale-factor=1",
            "--hide-scrollbars",
            "--virtual-time-budget=2000",
            f"--screenshot={out_path}",
            tmp_html.as_uri(),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
        if res.returncode != 0:
            raise RuntimeError(
                f"Headless Chrome failed (rc={res.returncode}): {res.stderr.strip()[:400]}"
            )

    verify_png_dimensions(out_path, 1200, 630)
    print(
        f"Rendered {out_path} (1200x630, {out_path.stat().st_size:,} B) "
        f"with catalog={stats['catalog']:,}, accepted={stats['accepted']:,}, "
        f"gradeA={stats['grade_a']:,}, problems={stats['problems']:,}, fields={stats['fields']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
