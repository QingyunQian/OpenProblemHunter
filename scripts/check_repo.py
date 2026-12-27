#!/usr/bin/env python3
"""Repository integrity, link, website, and hygiene checks for OpenProblemHunter.

Uses Python 3 standard library only. Exits non-zero if any required check fails.
"""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Set, Tuple

REPO_ROOT = Path(__file__).resolve().parent.parent

BINARY_SUFFIXES = {
    ".png",
    ".jpg",
    ".jpeg",
    ".gif",
    ".webp",
    ".ico",
    ".pdf",
    ".npz",
    ".npy",
    ".bin",
    ".gz",
    ".zip",
    ".tar",
    ".xz",
    ".bz2",
    ".woff",
    ".woff2",
    ".so",
    ".dylib",
}

UNWANTED_FILENAMES = {"issue.md", "AGENTS.md", ".DS_Store", ".env"}
UNWANTED_DIRS = {"__pycache__"}
UNWANTED_SUFFIXES = {".pyc", ".pem", ".key"}

SIZE_WARN_BYTES = 10 * 1024 * 1024  # 10 MiB

TOPIC_DIRS: Set[str] = {
    "high-energy",
    "gravitation",
    "astrophysics",
    "nuclear",
    "cosmology",
    "quantum-information",
    "quantum-physics",
    "optics-photonics",
    "atomic-molecular",
    "condensed-matter",
    "statistical",
    "plasma",
    "soft-matter",
    "materials",
    "mathematical-physics",
    "fluid-dynamics",
    "nonlinear-dynamics",
    "biophysics",
    "interdisciplinary",
}


def extract_problem_rel(raw_rel: str) -> str | None:
    cleaned = raw_rel.strip().strip("/")
    if not cleaned or cleaned == "README.md":
        return None
    parts = cleaned.split("/")
    if parts[0] in TOPIC_DIRS:
        if len(parts) < 2 or parts[1] == "README.md":
            return None
        return f"{parts[0]}/{parts[1]}"
    return parts[0]


def discover_problem_dirs(problems_root: Path | None = None) -> Set[str]:
    root = problems_root if problems_root is not None else (REPO_ROOT / "problems")
    found: Set[str] = set()
    for p in root.iterdir():
        if not p.is_dir():
            continue
        if p.name in TOPIC_DIRS:
            for sub in p.iterdir():
                if sub.is_dir():
                    found.add(f"{p.name}/{sub.name}")
        else:
            found.add(p.name)
    return found


def git_ls_files() -> List[str]:
    out = subprocess.check_output(
        ["git", "-C", str(REPO_ROOT), "ls-files"], text=True
    )
    return [line for line in out.splitlines() if line]


def gh_slug(heading: str) -> str:
    s = heading.strip().lower()
    s = re.sub(r"[^\w\s-]", "", s)
    return s.replace(" ", "-")


def check_sha256sums() -> Tuple[bool, List[str]]:
    sha_files = sorted(REPO_ROOT.rglob("SHA256SUMS"))
    errors: List[str] = []
    passed = 0
    for sf in sha_files:
        base = sf.parent
        rel_sf = sf.relative_to(REPO_ROOT)
        file_ok = True
        for lineno, raw in enumerate(
            sf.read_text(encoding="utf-8", errors="replace").splitlines(), 1
        ):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            m = re.match(r"^([0-9a-fA-F]{64})\s+\*?(.+)$", line)
            if not m:
                errors.append(f"{rel_sf}:{lineno}: malformed entry: {line[:60]}")
                file_ok = False
                continue
            expected, rel = m.group(1).lower(), m.group(2).strip()
            target = base / rel
            if not target.is_file():
                errors.append(f"{rel_sf}:{lineno}: missing file: {rel}")
                file_ok = False
                continue
            actual = hashlib.sha256(target.read_bytes()).hexdigest()
            if actual != expected:
                errors.append(f"{rel_sf}:{lineno}: checksum mismatch: {rel}")
                file_ok = False
        if file_ok:
            passed += 1
    print(f"[1/5] SHA256SUMS: {passed}/{len(sha_files)} passed")
    return not errors, errors


def check_markdown_docs() -> Tuple[bool, List[str]]:
    docs = ["README.md", "INDEX.md", "PUBLICATIONS.md"]
    errors: List[str] = []
    headings_map: Dict[str, Set[str]] = {}
    for name in docs:
        text = (REPO_ROOT / name).read_text(encoding="utf-8", errors="replace")
        headings_map[name] = {
            gh_slug(h) for h in re.findall(r"^#{1,6}\s+(.+)$", text, flags=re.M)
        }

    total_links = 0
    for name in docs:
        text = (REPO_ROOT / name).read_text(encoding="utf-8", errors="replace")
        # Links
        for target in re.findall(r"\[[^\]]*\]\(([^)]+)\)", text):
            total_links += 1
            if target.startswith(("http://", "https://", "mailto:")):
                continue
            if target.startswith("#"):
                anchor = target[1:]
                if anchor not in headings_map[name]:
                    errors.append(f"{name}: broken internal anchor #{anchor}")
                continue
            path_part, _, anchor = target.partition("#")
            if path_part and not (REPO_ROOT / path_part).exists():
                errors.append(f"{name}: broken relative link {target}")
                continue
            if anchor and path_part in headings_map:
                if anchor not in headings_map[path_part]:
                    errors.append(
                        f"{name}: broken cross-file anchor {path_part}#{anchor}"
                    )

        # Tables
        expected_cols = None
        for lineno, line in enumerate(text.splitlines(), 1):
            if line.startswith("|"):
                pipes = len(re.findall(r"(?<!\\)\|", line))
                cols = pipes - 1
                if expected_cols is None:
                    expected_cols = cols
                elif cols != expected_cols:
                    errors.append(
                        f"{name}:{lineno}: table column count {cols} != {expected_cols}"
                    )
            else:
                expected_cols = None

    print(f"[2/5] Markdown docs ({', '.join(docs)}): {total_links} links checked")
    return not errors, errors


def check_docs_site() -> Tuple[bool, List[str]]:
    errors: List[str] = []
    data_path = REPO_ROOT / "docs/data.js"
    particles_path = REPO_ROOT / "docs/particles.js"
    raw = data_path.read_text(encoding="utf-8")
    m = re.search(r"window\.RESULTS\s*=\s*(\{.*\})\s*;?\s*$", raw, re.S)
    if not m:
        return False, ["docs/data.js: could not parse window.RESULTS JSON object"]
    try:
        data = json.loads(m.group(1))
    except json.JSONDecodeError as exc:
        return False, [f"docs/data.js: invalid JSON ({exc})"]

    fields = data.get("fields", [])
    sum_acc = sum(f.get("accepted", 0) for f in fields)
    sum_ga = sum(f.get("gradeA", 0) for f in fields)
    if data.get("total") != sum_acc:
        errors.append(
            f"docs/data.js: total ({data.get('total')}) != sum of fields accepted ({sum_acc})"
        )
    if data.get("gradeA") != sum_ga:
        errors.append(
            f"docs/data.js: gradeA ({data.get('gradeA')}) != sum of fields gradeA ({sum_ga})"
        )

    particles_src = particles_path.read_text(encoding="utf-8")
    shape_keys = set(
        re.findall(r"^\s{4}([a-z]{2}):\s*(?:i\s*=>|\(\(\)\s*=>)", particles_src, re.M)
    )
    prefix = "https://github.com/QingyunQian/OpenProblemHunter/tree/main/"
    checked_urls = 0
    for f in fields:
        key = f.get("key", "")
        if key not in shape_keys:
            errors.append(
                f"docs/data.js: field key '{key}' missing from docs/particles.js shapes"
            )
        for item in f.get("featured", []) + f.get("all", []):
            url = item.get("url", "")
            if url.startswith(prefix):
                checked_urls += 1
                rel = url[len(prefix) :].rstrip("/")
                if not (REPO_ROOT / rel).exists():
                    errors.append(f"docs/data.js: broken repo URL {url}")

    print(
        f"[3/5] docs/ site: {len(fields)} fields, {checked_urls} repo URLs, "
        f"{len(shape_keys)} particle shapes checked"
    )
    return not errors, errors


def check_coverage_and_publications() -> Tuple[bool, List[str]]:
    errors: List[str] = []
    idx_text = (REPO_ROOT / "INDEX.md").read_text(encoding="utf-8", errors="replace")
    indexed_dirs = {
        rel
        for raw_rel in re.findall(r"\(problems/([^)#]+?)/?\)", idx_text)
        if (rel := extract_problem_rel(raw_rel)) is not None
    }
    disk_dirs = discover_problem_dirs()
    unindexed = sorted(disk_dirs - indexed_dirs)
    if unindexed:
        print(
            f"  WARN: {len(unindexed)} problems/ dirs not yet listed in INDEX.md "
            f"(e.g. {', '.join(unindexed[:5])})"
        )
    for d in sorted(indexed_dirs - disk_dirs):
        errors.append(f"INDEX.md: references missing directory problems/{d}/")
    for d in sorted(disk_dirs):
        if not (REPO_ROOT / "problems" / d / "README.md").is_file():
            errors.append(f"problems/{d}/: missing top-level README.md")

    # Build directory -> status map from INDEX.md
    idx_status: Dict[str, str] = {}
    for line in idx_text.splitlines():
        if line.startswith("| [") and "(problems/" in line:
            cols = [c.strip() for c in re.split(r"(?<!\\)\|", line.strip().strip("|"))]
            m = re.search(r"\((problems/[^)]+)\)", cols[0])
            if m and len(cols) >= 4:
                idx_status[m.group(1).rstrip("/")] = cols[2]

    pub_text = (REPO_ROOT / "PUBLICATIONS.md").read_text(
        encoding="utf-8", errors="replace"
    )
    checked_pub = 0
    for lineno, line in enumerate(pub_text.splitlines(), 1):
        if not (line.startswith("|") and "problems/" in line):
            continue
        dirs = [d.rstrip("/") for d in re.findall(r"\((problems/[^)]+)\)", line)]
        for d in dirs:
            if not (REPO_ROOT / d).is_dir():
                errors.append(f"PUBLICATIONS.md:{lineno}: missing directory {d}")
        cols = [c.strip() for c in re.split(r"(?<!\\)\|", line.strip().strip("|"))]
        if len(dirs) == 1 and len(cols) >= 4:
            pub_st = cols[3]
            idx_st = idx_status.get(dirs[0])
            checked_pub += 1
            if idx_st is not None and pub_st != idx_st:
                errors.append(
                    f"PUBLICATIONS.md:{lineno}: status mismatch for {dirs[0]} "
                    f"(PUBLICATIONS='{pub_st}' vs INDEX='{idx_st}')"
                )

    print(
        f"[4/5] Coverage & alignment: {len(disk_dirs)} problems/ dirs, "
        f"{checked_pub} single-problem PUBLICATIONS.md rows checked"
    )
    return not errors, errors


def check_hygiene_and_privacy(tracked_files: List[str]) -> Tuple[bool, List[str]]:
    errors: List[str] = []
    warnings: List[str] = []

    # Generic patterns only (do not embed private identifiers, aliases, or IPs in repo)
    secret_patterns = [
        (
            "private_ip",
            re.compile(
                r"\b(?!(?:10\.0\.0\.0|172\.16\.0\.0|192\.168\.0\.0)\b)"
                r"(?:10\.(?:[0-9]|[1-9][0-9]|1[0-9]{2}|2[0-4][0-9]|25[0-5])"
                r"|192\.168|172\.(?:1[6-9]|2\d|3[01]))"
                r"\.\d{1,3}\.\d{1,3}\b(?!/\d{1,2}\b)"
            ),
        ),
        (
            "secret_token",
            re.compile(
                r"(?:\bghp_[A-Za-z0-9]{20,}\b|\bgho_[A-Za-z0-9]{20,}\b"
                r"|-----BEGIN (?:RSA|OPENSSH|EC|DSA) PRIVATE KEY-----"
                r"|(?<![A-Za-z0-9_-])sk-(?:proj-)?[A-Za-z0-9_-]{32,}\b)"
            ),
        ),
        (
            "local_home_path",
            re.compile(
                r"(?<![A-Za-z0-9.:_-])(?:/Users/(?!<)[A-Za-z0-9._-]+/"
                r"|/home/(?!<)[A-Za-z0-9._-]+/"
                r"|C:\\Users\\(?!<)[A-Za-z0-9._-]+\\)"
            ),
        ),
        (
            "ssh_config_host",
            re.compile(
                r"\bHostName\s+(?!<)(?:\d{1,3}(?:\.\d{1,3}){3}|[A-Za-z0-9-]+(?:\.[A-Za-z0-9-]+)+)"
            ),
        ),
        (
            "edu_email",
            re.compile(
                r"\b[A-Za-z0-9._%+-]+@(?:[A-Za-z0-9-]+\.)+edu(?:\.[a-z]{2})?\b",
                re.I,
            ),
        ),
    ]

    for rel in tracked_files:
        parts = rel.split("/")
        name = parts[-1]
        if name in UNWANTED_FILENAMES or any(p in UNWANTED_DIRS for p in parts[:-1]):
            errors.append(f"hygiene: unwanted tracked file {rel}")
            continue
        if Path(rel).suffix.lower() in UNWANTED_SUFFIXES:
            errors.append(f"hygiene: disallowed file extension {rel}")
            continue

        p = REPO_ROOT / rel
        if not p.is_file():
            continue
        size = p.stat().st_size
        if size > SIZE_WARN_BYTES:
            warnings.append(f"size warning: {rel} ({size / 1024 / 1024:.2f} MB)")

        if rel == "scripts/check_repo.py":
            continue
        if p.suffix.lower() in BINARY_SUFFIXES:
            continue

        text = p.read_text(encoding="utf-8", errors="ignore")
        is_trace_jsonl = "trace" in parts[:-1] and p.suffix.lower() == ".jsonl"
        for label, rx in secret_patterns:
            if rx.search(text):
                if label == "edu_email" and is_trace_jsonl:
                    warnings.append(f"privacy notice (edu_email in trace): {rel}")
                else:
                    errors.append(f"privacy ({label}): match in {rel}")

    print(
        f"[5/5] Privacy, hygiene & size: {len(tracked_files)} tracked files scanned "
        f"({len(warnings)} warnings)"
    )
    for w in warnings:
        print(f"  WARN: {w}")
    return not errors, errors


def main() -> int:
    tracked = git_ls_files()
    all_ok = True
    all_errors: List[str] = []

    for fn in (
        check_sha256sums,
        check_markdown_docs,
        check_docs_site,
        check_coverage_and_publications,
        lambda: check_hygiene_and_privacy(tracked),
    ):
        ok, errs = fn()
        if not ok:
            all_ok = False
            all_errors.extend(errs)

    if not all_ok:
        print("\nFAILED:")
        for e in all_errors[:100]:
            print(f"  - {e}")
        if len(all_errors) > 100:
            print(f"  ... (+{len(all_errors) - 100} more errors)")
        return 1

    print("\nALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
