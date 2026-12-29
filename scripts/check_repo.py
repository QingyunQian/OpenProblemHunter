#!/usr/bin/env python3
"""Repository integrity, link, website, and hygiene checks for OpenProblemHunter.

Uses Python 3 standard library only. Exits non-zero if any required check fails.
"""

from __future__ import annotations

import argparse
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

# Frozen historical red-team traces (verified by SHA256SUMS) containing only
# cited third-party arXiv author .edu emails. All other secret/privacy patterns
# remain strictly enforced on these files.
ARCHIVED_CITED_EMAIL_TRACES: Set[str] = {
    "challenges/2026-12-26-red-team-batch/trace/hunter1_session_trajectory_redacted.jsonl",
    "challenges/2026-12-26-red-team-batch/trace/hunter2_session_trajectory_redacted.jsonl",
    "challenges/2026-12-27-red-team-batch-2/trace/hunter_r2c_session_trajectory_redacted.jsonl",
    "challenges/2026-12-27-red-team-batch-3/trace/hunter_r3b_session_trajectory_redacted.jsonl",
    "challenges/2026-12-27-red-team-batch-3/trace/hunter_r3c_session_trajectory_redacted.jsonl",
    "challenges/2026-12-27-red-team-batch-4/trace/hunter_r4b_session_trajectory_redacted.jsonl",
    "challenges/2026-12-27-red-team-batch-4/trace/hunter_r4c_session_trajectory_redacted.jsonl",
}

# POSIX ERE superset of all 5 secret_patterns for fast multi-threaded git grep prefiltering.
GREP_SUPERSET_PATTERN = (
    r"((10|192\.168|172\.(1[6-9]|2[0-9]|3[01]))\.[0-9]+\.[0-9]+"
    r"|gh[po]_[A-Za-z0-9]{20}"
    r"|BEGIN (RSA|OPENSSH|EC|DSA) PRIVATE KEY"
    r"|sk-(proj-)?[A-Za-z0-9_-]{32}"
    r"|/(Users|home)/"
    r"|C:\\Users\\"
    r"|HostName[[:space:]]+"
    r"|@[^[:space:]]+\.edu)"
)

SUBDIR_READMES = [
    "problems/README.md",
    "challenges/README.md",
    "proposals/README.md",
    "verifiers/README.md",
    "evidence/README.md",
]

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
        ["git", "-C", str(REPO_ROOT), "ls-files", "-z"]
    )
    return [line.decode("utf-8", errors="surrogateescape") for line in out.split(b"\0") if line]


def git_changed_files(base_ref: str) -> List[str]:
    """Return ACMR files changed between base_ref and HEAD plus any local tracked edits."""
    changed: Set[str] = set()
    cmds = [
        ["git", "-C", str(REPO_ROOT), "diff", "--name-only", "-z", "--diff-filter=ACMR", base_ref, "HEAD"],
        ["git", "-C", str(REPO_ROOT), "diff", "--name-only", "-z", "--diff-filter=ACMR", "HEAD"],
        ["git", "-C", str(REPO_ROOT), "diff", "--cached", "--name-only", "-z", "--diff-filter=ACMR"],
    ]
    for cmd in cmds:
        out = subprocess.check_output(cmd)
        for item in out.split(b"\0"):
            if item:
                changed.add(item.decode("utf-8", errors="surrogateescape"))
    return sorted(changed)


def git_grep_privacy_candidates() -> List[str] | None:
    """Use multi-threaded git grep to narrow tracked files to privacy-regex candidates.

    Returns None on unexpected git grep error (exit >= 2) so caller falls back to full scan.
    """
    res = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "grep", "-I", "-l", "-z", "-E", "-i", GREP_SUPERSET_PATTERN],
        capture_output=True,
    )
    if res.returncode == 1:
        return []
    if res.returncode != 0:
        return None
    return [
        item.decode("utf-8", errors="surrogateescape")
        for item in res.stdout.split(b"\0")
        if item
    ]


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
    root_docs = ["README.md", "INDEX.md", "PUBLICATIONS.md"]
    all_docs = root_docs + [d for d in SUBDIR_READMES if (REPO_ROOT / d).is_file()]
    errors: List[str] = []
    headings_map: Dict[str, Set[str]] = {}
    for name in all_docs:
        text = (REPO_ROOT / name).read_text(encoding="utf-8", errors="replace")
        headings_map[name] = {
            gh_slug(h) for h in re.findall(r"^#{1,6}\s+(.+)$", text, flags=re.M)
        }

    total_links = 0
    for name in all_docs:
        doc_path = REPO_ROOT / name
        base_dir = doc_path.parent
        text = doc_path.read_text(encoding="utf-8", errors="replace")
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
            resolved = (base_dir / path_part).resolve() if path_part else doc_path
            if path_part and not resolved.exists():
                errors.append(f"{name}: broken relative link {target}")
                continue
            if anchor and path_part:
                try:
                    rel_target = resolved.relative_to(REPO_ROOT.resolve()).as_posix()
                except ValueError:
                    rel_target = None
                if rel_target and rel_target in headings_map:
                    if anchor not in headings_map[rel_target]:
                        errors.append(
                            f"{name}: broken cross-file anchor {path_part}#{anchor}"
                        )

        # Tables (validate column counts on root documentation indexes)
        if name in root_docs:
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

    print(
        f"[2/5] Markdown docs ({len(root_docs)} root + {len(all_docs) - len(root_docs)} subdir READMEs): "
        f"{total_links} links checked"
    )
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
    base = data.get("base", "")
    checked_urls = 0
    for f in fields:
        key = f.get("key", "")
        if key not in shape_keys:
            errors.append(
                f"docs/data.js: field key '{key}' missing from docs/particles.js shapes"
            )
        for item in f.get("featured", []) + f.get("all", []):
            url = item.get("url", "")
            full_url = url if url.startswith(("http://", "https://")) else (base + url)
            if full_url.startswith(prefix):
                checked_urls += 1
                rel = full_url[len(prefix) :].rstrip("/")
                if not (REPO_ROOT / rel).exists():
                    errors.append(f"docs/data.js: broken repo URL {full_url}")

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

    pub_text = (REPO_ROOT / "PUBLICATIONS.md").read_text(
        encoding="utf-8", errors="replace"
    )
    checked_pub_dirs = 0
    for lineno, line in enumerate(pub_text.splitlines(), 1):
        if not (line.startswith("|") and "problems/" in line):
            continue
        dirs = [d.rstrip("/") for d in re.findall(r"\((problems/[^)]+)\)", line)]
        for d in dirs:
            checked_pub_dirs += 1
            if not (REPO_ROOT / d).is_dir():
                errors.append(f"PUBLICATIONS.md:{lineno}: missing directory {d}")

    print(
        f"[4/5] Coverage & alignment: {len(disk_dirs)} problems/ dirs, "
        f"{checked_pub_dirs} archived PUBLICATIONS.md links checked"
    )
    return not errors, errors


def check_hygiene_and_privacy(
    tracked_files: List[str],
    base_ref: str | None = None,
    full_privacy: bool = False,
) -> Tuple[bool, List[str]]:
    errors: List[str] = []
    warnings: List[str] = []

    # Generic patterns only (do not embed private identifiers, aliases, or IPs in repo)
    secret_patterns = [
        (
            "private_ip",
            re.compile(
                # Exactly four dotted octets: skip DOIs/version strings such as
                # "doi=10.1.1.519.1668" (no leading "digit." and no trailing ".digit").
                r"(?<![\d.])(?!(?:10\.0\.0\.0|172\.16\.0\.0|192\.168\.0\.0)\b)"
                r"(?:10\.(?:[0-9]|[1-9][0-9]|1[0-9]{2}|2[0-4][0-9]|25[0-5])"
                r"|192\.168|172\.(?:1[6-9]|2\d|3[01]))"
                r"\.\d{1,3}\.\d{1,3}\b(?!/\d{1,2}\b)(?!\.\d)"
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

    # Always run path/filename/size hygiene over every tracked file.
    clean_tracked: Set[str] = set()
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
        clean_tracked.add(rel)

    # Narrow content privacy scan either incrementally (--base) or via git grep prefilter.
    if base_ref and not full_privacy:
        mode = f"incremental vs {base_ref}"
        candidates = [rel for rel in git_changed_files(base_ref) if rel in clean_tracked]
    else:
        grep_hits = git_grep_privacy_candidates()
        if grep_hits is not None:
            mode = "full (git grep prefilter)"
            candidates = [rel for rel in grep_hits if rel in clean_tracked]
        else:
            mode = "full (python fallback)"
            candidates = sorted(clean_tracked)

    scanned_content = 0
    for rel in candidates:
        if rel == "scripts/check_repo.py":
            continue
        p = REPO_ROOT / rel
        if not p.is_file() or p.suffix.lower() in BINARY_SUFFIXES:
            continue
        scanned_content += 1
        parts = rel.split("/")
        text = p.read_text(encoding="utf-8", errors="ignore")
        is_trace_jsonl = "trace" in parts[:-1] and p.suffix.lower() == ".jsonl"
        for label, rx in secret_patterns:
            if label == "edu_email" and rel in ARCHIVED_CITED_EMAIL_TRACES:
                continue
            if rx.search(text):
                if label == "edu_email" and is_trace_jsonl:
                    warnings.append(f"privacy notice (edu_email in trace): {rel}")
                else:
                    errors.append(f"privacy ({label}): match in {rel}")

    print(
        f"[5/5] Privacy, hygiene & size: {len(tracked_files)} tracked checked, "
        f"{scanned_content} content-scanned [{mode}] ({len(warnings)} warnings)"
    )
    for w in warnings:
        print(f"  WARN: {w}")
    return not errors, errors


def check_new_problem_layout(base_ref: str) -> Tuple[bool, List[str]]:
    """Enforce two-level topic directory layout for newly added problems/ dirs only."""
    out = subprocess.check_output(
        [
            "git",
            "-C",
            str(REPO_ROOT),
            "diff",
            "--name-only",
            "-z",
            "--diff-filter=A",
            base_ref,
            "--",
            "problems/",
        ]
    )
    added = [
        item.decode("utf-8", errors="surrogateescape")
        for item in out.split(b"\0")
        if item
    ]
    errors: List[str] = []
    seen_existing: Dict[str, bool] = {}
    reported: Set[str] = set()
    checked = 0

    for rel in added:
        parts = rel.split("/")
        if len(parts) < 2 or parts[0] != "problems":
            continue
        if len(parts) == 2 and parts[1] == "README.md":
            continue
        seg1 = parts[1]
        if seg1 in TOPIC_DIRS:
            checked += 1
            if len(parts) == 3 and parts[2] != "README.md":
                msg = (
                    f"layout: new file '{rel}' must sit inside a problem subdirectory "
                    f"'problems/{seg1}/<PC-ID>-<slug>/' (see problems/README.md)"
                )
                if msg not in reported:
                    reported.add(msg)
                    errors.append(msg)
            continue

        if len(parts) == 2:
            # Stray file directly under problems/
            msg = (
                f"layout: new file '{rel}' must be placed under one of the 19 canonical "
                "topic directories (problems/<field-slug>/<PC-ID>-<slug>/); see problems/README.md"
            )
            if msg not in reported:
                reported.add(msg)
                errors.append(msg)
            continue

        checked += 1
        if seg1 not in seen_existing:
            res = subprocess.run(
                ["git", "-C", str(REPO_ROOT), "ls-tree", "-d", base_ref, "--", f"problems/{seg1}"],
                capture_output=True,
                text=True,
            )
            seen_existing[seg1] = res.returncode == 0 and bool(res.stdout.strip())
        if not seen_existing[seg1]:
            key = f"problems/{seg1}/"
            if key not in reported:
                reported.add(key)
                errors.append(
                    f"layout: new problem directory '{key}' must be placed under one of the "
                    "19 canonical topic directories (problems/<field-slug>/...); see problems/README.md"
                )

    print(
        f"[6/6] New-problem layout gate vs {base_ref}: {checked} added problem files checked "
        f"({len(errors)} violations)"
    )
    return not errors, errors


def parse_args(argv: List[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--base",
        default=None,
        help="Git ref to diff against for incremental Step 5 privacy scan and Step 6 layout gate.",
    )
    parser.add_argument(
        "--full-privacy",
        action="store_true",
        help="Force full-repository Step 5 content scan even when --base is provided.",
    )
    parser.add_argument(
        "--no-layout-check",
        action="store_true",
        help="Skip Step 6 new-problem layout check even when --base is provided.",
    )
    return parser.parse_args(argv)


def main(argv: List[str] | None = None) -> int:
    args = parse_args(argv)
    tracked = git_ls_files()
    all_ok = True
    all_errors: List[str] = []

    checks = [
        check_sha256sums,
        check_markdown_docs,
        check_docs_site,
        check_coverage_and_publications,
        lambda: check_hygiene_and_privacy(
            tracked, base_ref=args.base, full_privacy=args.full_privacy
        ),
    ]
    if args.base and not args.no_layout_check:
        checks.append(lambda: check_new_problem_layout(args.base))

    for fn in checks:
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
