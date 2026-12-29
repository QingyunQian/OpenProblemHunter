#!/usr/bin/env python3
"""Deterministic sync of Physics Commons grades, live GitHub issues, and repo indexes.

Uses Python 3 standard library only. Updates INDEX.md, README.md, docs/data.js,
docs/index.html, and subdirectory counts in challenges/README.md, proposals/README.md,
and evidence/README.md.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parent.parent

REPO_TREE_PREFIX = "https://github.com/QingyunQian/OpenProblemHunter/tree/main/"
USER_AGENT = "OpenProblemHunter-Sync/1.0"
GH_API_ISSUES = "https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues"
UPSTREAM_URLS = {
    "commons_contributions.json": [
        "https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/main/data/commons_contributions.json",
        "https://openrsi.foundation/openrsi-physics/data/commons_contributions.json",
    ],
    "commons_index.json": [
        "https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/main/data/commons/index.json",
        "https://openrsi.foundation/openrsi-physics/data/commons/index.json",
    ],
    "count.json": [
        "https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/main/data/commons/count.json",
        "https://openrsi.foundation/openrsi-physics/data/commons/count.json",
    ],
}

STATUS_RANK = {"Grade A": 0, "Grade B": 1, "Grade C": 2, "Accepted": 3}

TOPIC_DIRS = {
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

DEFAULT_11 = {
    "Quantum information": "qi",
    "Quantum physics": "qp",
    "Condensed matter": "cm",
    "Materials": "cm",
    "Statistical physics": "st",
    "Soft matter": "st",
    "Plasma physics": "st",
    "Optics & photonics": "am",
    "Atomic & molecular": "am",
    "Mathematical physics": "dy",
    "Fluid dynamics": "fl",
    "Nonlinear dynamics": "dy",
    "Gravitation": "gr",
    "Cosmology": "gr",
    "Astrophysics": "gr",
    "High-energy physics": "he",
    "Nuclear physics": "he",
    "Biophysics": "bi",
    "Interdisciplinary": "bi",
}

OTHER_SUB_LABEL = {
    ("qi", "Quantum information"): "Other",
    ("qp", "Quantum physics"): "Other",
    ("cm", "Condensed matter"): "Condensed matter: other",
    ("cm", "Materials"): "Materials: other",
    ("st", "Statistical physics"): "Statistical: other",
    ("st", "Soft matter"): "Soft matter: other",
    ("st", "Plasma physics"): "Plasma: other",
    ("am", "Optics & photonics"): "Optics: other",
    ("am", "Atomic & molecular"): "Atomic: other",
    ("dy", "Mathematical physics"): "Math physics: other",
    ("fl", "Fluid dynamics"): "Other",
    ("dy", "Nonlinear dynamics"): "Nonlinear: other",
    ("gr", "Gravitation"): "Gravitation: other",
    ("gr", "Astrophysics"): "Astrophysics: other",
    ("gr", "Cosmology"): "Cosmology: other",
    ("he", "High-energy physics"): "High energy: other",
    ("he", "Nuclear physics"): "Nuclear: other",
    ("bi", "Biophysics"): "Biophysics: other",
    ("bi", "Interdisciplinary"): "Interdisc.: other",
}

NEW_SUB_INSERT_BEFORE = {
    ("fl", "Regularity of fluid equations"): "Other",
    ("fl", "Convection, mixing & dynamos"): "Other",
    ("dy", "Billiards"): "Nonlinear: other",
    ("dy", "Hyperbolic & chaotic dynamics"): "Nonlinear: other",
    ("gr", "Stars & nucleosynthesis"): "Astrophysics: other",
    ("gr", "Reionization & intergalactic gas"): "Cosmology: other",
    ("st", "Active matter"): "Soft matter: other",
    ("st", "Colloids & electrolytes"): "Soft matter: other",
    ("st", "Granular flows & suspensions"): "Soft matter: other",
    ("am", "Strong-field & ultrafast optics"): "Optics: other",
    ("am", "Strong-field & attosecond"): "Atomic: other",
}

SUB_ALIAS = {
    ("pk", "Packing & optimal configurations"): "Packings & point configurations",
}

GFM_INLINE_MATH_RE = re.compile(r"\$`([^`]+)`\$")
MD_LINK_RE = re.compile(r"\[[^\]]+\]\(https?://[^)]+\)")


def normalize_gfm_math(text: str) -> str:
    return GFM_INLINE_MATH_RE.sub(r"$\1$", text)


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


def discover_disk_problem_dirs(problems_root: Path) -> list[str]:
    found: list[str] = []
    for p in problems_root.iterdir():
        if not p.is_dir():
            continue
        if p.name in TOPIC_DIRS:
            for sub in p.iterdir():
                if sub.is_dir():
                    found.append(f"{p.name}/{sub.name}")
        else:
            found.append(p.name)
    return sorted(found)


def pc_sort_key(label: str) -> tuple[int, int, str]:
    m = re.search(r"PC-0*(\d+)", label, re.I)
    if m:
        return (0, int(m.group(1)), label)
    m2 = re.search(r"Problem\s+0*(\d+)", label, re.I)
    if m2:
        return (1, int(m2.group(1)), label)
    m3 = re.search(r"Issue\s+0*(\d+)", label, re.I)
    if m3:
        return (2, int(m3.group(1)), label)
    return (3, 0, label)


def norm_pc(text: str) -> str:
    m = re.search(r"PC-0*(\d+)", text or "", re.I)
    if m:
        return f"PC-{int(m.group(1))}"
    m2 = re.search(r"Problem[- ]0*(\d+)", text or "", re.I)
    if m2:
        return f"Problem {int(m2.group(1))}"
    return text


def unwrap_md_title(text: str) -> str:
    s = re.sub(r"\[([^\]]+)\]\(https?://[^)]+\)", r"\1", text).strip()
    s = re.sub(r"^PC-0*\d+\s*[·|:—–-]\s*", "", s).strip()
    return normalize_gfm_math(s)


def clean_readme_summary(dir_name: str, pc: str) -> str:
    readme = REPO / "problems" / dir_name / "README.md"
    first_heading = ""
    for line in readme.read_text(encoding="utf-8", errors="replace").splitlines():
        s = line.strip()
        if s.startswith("# "):
            first_heading = s[2:].strip()
            break
    if not first_heading:
        return pc
    first_heading = unwrap_md_title(first_heading)
    first_heading = first_heading.replace("|", "\\|").strip()
    return first_heading


def gh_status(item: dict[str, Any]) -> str:
    lbls = {l["name"] for l in item.get("labels", [])}
    if "accepted" in lbls:
        return "Accepted"
    if lbls & {"not-accepted", "withdrawn", "duplicate"}:
        return "Not accepted"
    if lbls & {"needs-changes", "needs-info", "needs-trace"}:
        return "Changes requested"
    if "needs-review" in lbls:
        return "Under review"
    return "Under review"


def get_github_token() -> str | None:
    for env_key in ("GITHUB_TOKEN", "GH_TOKEN"):
        val = os.environ.get(env_key, "").strip()
        if val:
            return val
    try:
        out = subprocess.check_output(
            ["gh", "auth", "token"], stderr=subprocess.DEVNULL, text=True, timeout=5
        ).strip()
        return out or None
    except Exception:
        return None


def http_get_bytes(url: str, headers: dict[str, str] | None = None, timeout: int = 30) -> tuple[bytes, Any]:
    hdrs = {"User-Agent": USER_AGENT}
    if headers:
        hdrs.update(headers)
    last_exc: Exception | None = None
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers=hdrs)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read(), resp.headers
        except Exception as exc:
            last_exc = exc
            if attempt < 2:
                time.sleep(2 ** attempt)
    assert last_exc is not None
    raise last_exc


def fetch_upstream_json(cache_dir: Path, filename: str) -> Any:
    urls = UPSTREAM_URLS[filename]
    last_exc: Exception | None = None
    for url in urls:
        try:
            raw, _ = http_get_bytes(url, timeout=60)
            data = json.loads(raw.decode("utf-8"))
            (cache_dir / filename).write_bytes(raw)
            print(f"Fetched {filename} from {url} ({len(raw):,} B)")
            return data
        except Exception as exc:
            last_exc = exc
            print(f"  WARN: failed {url}: {exc}", file=sys.stderr)
    assert last_exc is not None
    raise RuntimeError(f"Could not fetch {filename}: {last_exc}")


def parse_next_link(link_header: str | None) -> str | None:
    if not link_header:
        return None
    for part in link_header.split(","):
        if 'rel="next"' in part:
            m = re.search(r"<([^>]+)>", part)
            if m:
                return m.group(1)
    return None


def fetch_github_issues(cache_dir: Path) -> list[dict[str, Any]]:
    cache_file = cache_dir / "qy_recent_all.json"
    existing_by_num: dict[int, dict[str, Any]] = {}
    since: str | None = None
    if cache_file.is_file():
        cached = json.loads(cache_file.read_text(encoding="utf-8"))
        for item in cached:
            if not item.get("pull_request") and "number" in item:
                existing_by_num[int(item["number"])] = item
        timestamps = [
            item["updated_at"]
            for item in existing_by_num.values()
            if item.get("updated_at")
        ]
        if timestamps:
            since = max(timestamps)

    params: dict[str, str] = {
        "creator": "QingyunQian",
        "state": "all",
        "per_page": "100",
        "sort": "updated",
        "direction": "asc",
    }
    if since:
        params["since"] = since
    url: str | None = f"{GH_API_ISSUES}?{urllib.parse.urlencode(params)}"

    headers = {"Accept": "application/vnd.github+json"}
    token = get_github_token()
    if token:
        headers["Authorization"] = f"Bearer {token}"

    fetched = 0
    pages = 0
    while url:
        raw, resp_headers = http_get_bytes(url, headers=headers, timeout=30)
        page_items = json.loads(raw.decode("utf-8"))
        pages += 1
        for item in page_items:
            if item.get("pull_request"):
                continue
            existing_by_num[int(item["number"])] = item
            fetched += 1
        url = parse_next_link(resp_headers.get("Link"))

    merged = sorted(existing_by_num.values(), key=lambda x: int(x["number"]))
    cache_file.write_text(
        json.dumps(merged, ensure_ascii=False), encoding="utf-8"
    )
    mode = f"incremental since {since}" if since else "full"
    print(f"Fetched {fetched} GitHub issues across {pages} page(s) [{mode}]; total cached={len(merged)}")
    return merged


def insert_new_subfield(
    existing_sub_order: dict[str, list[str]],
    fk: str,
    fname: str,
    sub_label: str,
) -> None:
    order = existing_sub_order[fk]
    if sub_label in order:
        return
    before = NEW_SUB_INSERT_BEFORE.get((fk, sub_label))
    if before and before in order:
        order.insert(order.index(before), sub_label)
        return
    other_label = OTHER_SUB_LABEL.get((fk, fname))
    if other_label and other_label in order:
        order.insert(order.index(other_label), sub_label)
        return
    if "Other" in order:
        order.insert(order.index("Other"), sub_label)
        return
    order.append(sub_label)


def clean_external_summary(result_text: str, pc: str) -> str:
    txt = normalize_gfm_math((result_text or "").replace("\r", " ").replace("\n", " "))
    txt = re.sub(r"\s+", " ", txt).strip()
    if not txt:
        return pc
    # Strip markdown links/bold noise for compact index rows.
    txt = re.sub(r"\[([^\]]+)\]\(https?://[^)]+\)", r"\1", txt)
    txt = txt.replace("**", "").replace("|", "\\|").strip()
    txt = re.sub(r"^\(Shortened;.*?\)$", "", txt).strip()
    # Keep first concise sentence up to ~200 chars without leaving unbalanced '$'.
    if len(txt) > 200:
        cut = txt.rfind(". ", 60, 200)
        if cut > 0 and txt[: cut + 1].count("$") % 2 == 0:
            txt = txt[: cut + 1]
        else:
            sp = txt.rfind(" ", 60, 200)
            cand = txt[:sp].rstrip(",;:") if sp > 0 else txt[:200]
            if cand.count("$") % 2 == 1:
                next_dollar = txt.find("$", len(cand))
                if 0 <= next_dollar <= 260:
                    cand = txt[: next_dollar + 1]
                else:
                    last_dollar = cand.rfind("$")
                    cand = cand[:last_dollar].rstrip(",;:")
            txt = cand + "…"
    return txt or pc


def insert_external_entries_into_index(
    idx_lines: list[str],
    ext_by_field: dict[str, list[tuple[str, str]]],
) -> tuple[list[str], int]:
    """Insert missing external accepted entries into each field's 'Not in `problems/` (N)' block."""
    if not ext_by_field:
        return idx_lines, 0
    out: list[str] = []
    i = 0
    inserted = 0
    while i < len(idx_lines):
        line = idx_lines[i]
        out.append(line)
        if line.startswith("### "):
            fname = line[4:].strip()
            new_rows = ext_by_field.get(fname, [])
            if new_rows:
                # Collect entire field section until next '### ' or '## '.
                i += 1
                sec: list[str] = []
                while i < len(idx_lines) and not idx_lines[i].startswith(("### ", "## ")):
                    sec.append(idx_lines[i])
                    i += 1
                # Look for existing "Not in `problems/` (N)" header in this section.
                header_idx = next(
                    (k for k, sl in enumerate(sec) if sl.startswith("Not in `problems/` (")),
                    None,
                )
                if header_idx is not None:
                    # Find table rows right after the header + separator.
                    tstart = header_idx + 1
                    while tstart < len(sec) and not sec[tstart].startswith("| ["):
                        tstart += 1
                    tend = tstart
                    while tend < len(sec) and sec[tend].startswith("| ["):
                        tend += 1
                    merged = list(sec[tstart:tend])
                    for pc, row_str in sorted(new_rows, key=lambda x: pc_sort_key(x[0])):
                        key_new = pc_sort_key(pc)
                        pos = len(merged)
                        for idx_pos, erow in enumerate(merged):
                            m = re.match(r"\|\s*\[([^\]]+)\]", erow)
                            if m:
                                ekey = pc_sort_key(m.group(1).split("/")[0].strip())
                                if ekey > key_new:
                                    pos = idx_pos
                                    break
                        merged.insert(pos, row_str)
                        inserted += 1
                    sec[header_idx] = re.sub(
                        r"\(\d+\)", f"({len(merged)})", sec[header_idx], count=1
                    )
                    sec = sec[:tstart] + merged + sec[tend:]
                else:
                    # Trim trailing blank lines, append a new "Not in `problems/` (N)" table.
                    while sec and sec[-1].strip() == "":
                        sec.pop()
                    sorted_rows = [
                        row_str
                        for _pc, row_str in sorted(new_rows, key=lambda x: pc_sort_key(x[0]))
                    ]
                    inserted += len(sorted_rows)
                    sec.extend(
                        [
                            "",
                            f"Not in `problems/` ({len(sorted_rows)}). These link to their materials in other repositories or in `verifiers/`:",
                            "",
                            "| Problem | Result | Status | Submission |",
                            "| :--- | :--- | :--- | :--- |",
                            *sorted_rows,
                            "",
                        ]
                    )
                out.extend(sec)
                continue
        i += 1
    return out, inserted


def update_subdir_readme_counts() -> None:
    for rel_dir, phrase in (
        ("challenges", r"(This directory contains )\d+( formal problem and checker challenge bundles)"),
        ("proposals", r"(This directory contains )\d+( proposed open problems)"),
        ("evidence", r"(This directory contains )\d+( dated cross-field evidence and review bundles)"),
    ):
        d = REPO / rel_dir
        rm = d / "README.md"
        if not d.is_dir() or not rm.is_file():
            continue
        count = sum(1 for x in d.iterdir() if x.is_dir() and not x.name.startswith("."))
        txt = rm.read_text(encoding="utf-8")
        new_txt, n = re.subn(phrase, rf"\g<1>{count}\g<2>", txt)
        if n == 1 and new_txt != txt:
            rm.write_text(new_txt, encoding="utf-8")
            print(f"Updated {rel_dir}/README.md count -> {count}")


def sync_all(cache_dir: Path, fetch: bool, date_str: str) -> None:
    if fetch:
        cc = fetch_upstream_json(cache_dir, "commons_contributions.json")
        cidx = fetch_upstream_json(cache_dir, "commons_index.json")
        count_data = fetch_upstream_json(cache_dir, "count.json")
        qy_all = fetch_github_issues(cache_dir)
    else:
        cc = json.loads((cache_dir / "commons_contributions.json").read_text(encoding="utf-8"))
        cidx = json.loads((cache_dir / "commons_index.json").read_text(encoding="utf-8"))
        count_data = json.loads((cache_dir / "count.json").read_text(encoding="utf-8"))
        qy_all = json.loads((cache_dir / "qy_recent_all.json").read_text(encoding="utf-8"))

    live_problem_count = int(count_data["count"])
    assert live_problem_count == int(cidx["count"]), (
        f"count.json ({live_problem_count}) != index.json ({cidx['count']})"
    )

    gh_by_num: dict[int, dict[str, Any]] = {
        int(i["number"]): i for i in qy_all if not i.get("pull_request")
    }

    disk_all_dirs = discover_disk_problem_dirs(REPO / "problems")

    # Map problems/dir -> GitHub issue (guard against copy-paste typo in issue body like #5674)
    dir_to_gh: dict[str, dict[str, Any]] = {}
    for num, item in sorted(gh_by_num.items()):
        body = item.get("body") or ""
        m = re.search(
            r"https://github\.com/QingyunQian/OpenProblemHunter/(?:tree|blob)/(?:[0-9a-f]+|main)/problems/([^\s)#]+)",
            body,
        )
        if not m:
            continue
        d = extract_problem_rel(m.group(1))
        if d is None:
            continue
        dir_pc = norm_pc(d)
        iss_pc = norm_pc(item.get("title", ""))
        if dir_pc.startswith("PC-") and iss_pc.startswith("PC-") and dir_pc != iss_pc:
            cands = [rel for rel in disk_all_dirs if norm_pc(rel) == iss_pc]
            if len(cands) == 1:
                print(f"  NOTE: Issue #{num} ({iss_pc}) body linked {d}; matching disk dir {cands[0]}")
                dir_to_gh[cands[0]] = item
            continue
        dir_to_gh[d] = item

    # 1-indexed metadata lookup from commons_index.json + cc["problems"]
    field_vals = cidx["values"]["field"]
    sub_vals = cidx["values"]["sub"]
    field_key_to_name = {f["key"]: f["name"] for f in cidx["fields"]}
    sub_slug_to_name = {
        (f["key"], s["slug"]): s["name"]
        for f in cidx["fields"]
        for s in f.get("subs", [])
    }

    r0 = cidx["rows"][0]
    assert r0[0] == 1
    assert field_vals[r0[2] - 1] == "quantum_information"
    assert sub_vals[r0[3] - 1] == "error-correction-and-magic-states"

    prob_meta: dict[str, tuple[str, str, str]] = {}
    for row in cidx["rows"]:
        no = row[0]
        fkey = field_vals[row[2] - 1]
        skey = sub_vals[row[3] - 1]
        prob_meta[f"PC-{no}"] = (
            fkey,
            field_key_to_name[fkey],
            sub_slug_to_name.get((fkey, skey), skey),
        )
    for p in cc["problems"].values():
        no = p.get("no")
        if no:
            fkey = p.get("field", "")
            skey = p.get("sub", "")
            prob_meta.setdefault(
                f"PC-{no}",
                (fkey, field_key_to_name.get(fkey, fkey), sub_slug_to_name.get((fkey, skey), skey)),
            )
    prob_meta["Problem 19"] = ("statistical", "Statistical physics", "Other")
    prob_meta["Problem 25"] = ("mathematical_physics", "Mathematical physics", "Packing & optimal configurations")

    # Unified accepted set: graded entries in commons_contributions.json + live accepted GH issues
    union_sols: dict[str, dict[str, Any]] = {}
    for k, s in cc["solutions"].items():
        contribs = s.get("contributors") or []
        txt = " ".join(
            (x.get("name", "") + " " + x.get("github", "") + " " + x.get("profile", ""))
            for x in contribs
        ).lower()
        mats = (s.get("materials", "") + " " + s.get("materials_original", "")).lower()
        if "qingyun" in txt or "qingyunqian" in str(k).lower() or "hmyuuu/op" in mats:
            entry = dict(s)
            entry["_status"] = f"Grade {s['grade']}" if s.get("grade") else "Accepted"
            union_sols[k] = entry

    gh_pending_accepted = 0
    for num, item in sorted(gh_by_num.items()):
        lbls = {l["name"] for l in item.get("labels", [])}
        if (
            "accepted" in lbls
            and (lbls & {"type:solution", "solution"} or "[PC-" in item.get("title", ""))
            and str(num) not in cc["solutions"]
        ):
            pc = norm_pc(item["title"])
            body = item.get("body") or ""
            m = re.search(
                r"https://github\.com/QingyunQian/OpenProblemHunter/(?:tree|blob)/(?:[0-9a-f]+|main)/problems/([^\s)#]+)",
                body,
            )
            rel_sub = extract_problem_rel(m.group(1)) if m else None
            rel_dir = f"problems/{rel_sub}" if rel_sub else ""
            union_sols[str(num)] = {
                "issue": num,
                "problem": pc,
                "grade": None,
                "_status": "Accepted",
                "_rel_dir": rel_dir,
            }
            gh_pending_accepted += 1

    total_accepted = len(union_sols)
    total_grade_a = sum(1 for s in union_sols.values() if s["_status"] == "Grade A")
    total_grade_b = sum(1 for s in union_sols.values() if s["_status"] == "Grade B")
    total_grade_c = sum(1 for s in union_sols.values() if s["_status"] == "Grade C")
    total_ungraded_acc = sum(1 for s in union_sols.values() if s["_status"] == "Accepted")
    total_problems = len({s["problem"] for s in union_sols.values()})
    print(
        f"Unified accepted set: {total_accepted} accepted "
        f"(A={total_grade_a}, B={total_grade_b}, C={total_grade_c}, Accepted={total_ungraded_acc} from GH), "
        f"{total_problems} distinct problems"
    )
    assert gh_pending_accepted == total_ungraded_acc
    assert total_accepted == total_grade_a + total_grade_b + total_grade_c + total_ungraded_acc

    # 19-field counts
    field19_acc: Counter[str] = Counter()
    field19_ga: Counter[str] = Counter()
    for s in union_sols.values():
        p = s["problem"]
        assert p in prob_meta, f"Missing prob_meta for {p}"
        fname = prob_meta[p][1]
        field19_acc[fname] += 1
        if s["_status"] == "Grade A":
            field19_ga[fname] += 1
    assert sum(field19_acc.values()) == total_accepted
    assert sum(field19_ga.values()) == total_grade_a

    # ------------------------------------------------------------------
    # 1. UPDATE INDEX.md
    # ------------------------------------------------------------------
    idx_path = REPO / "INDEX.md"
    idx_lines = idx_path.read_text(encoding="utf-8").splitlines()
    idx_lines[2] = re.sub(r"\d+ [A-Z][a-z]+ 20\d\d", date_str, idx_lines[2])

    indexed_dirs_before = {
        rel
        for raw_rel in re.findall(r"\(problems/([^)#]+?)/?\)", "\n".join(idx_lines))
        if (rel := extract_problem_rel(raw_rel)) is not None
    }
    disk_dirs = sorted(
        {
            rel
            for line in subprocess.check_output(
                ["git", "-C", str(REPO), "ls-tree", "-r", "--name-only", "HEAD", "problems/"],
                text=True,
            ).splitlines()
            if "/" in line and (rel := extract_problem_rel(line.split("/", 1)[1])) is not None
        }
    )
    unindexed_dirs = [d for d in disk_dirs if d not in indexed_dirs_before]
    print(f"Unindexed problems/ dirs to insert into INDEX.md: {len(unindexed_dirs)}")

    add_by_field: dict[str, list[tuple[str, str, str, str, str]]] = defaultdict(list)
    for d in unindexed_dirs:
        pc = norm_pc(d)
        assert pc in prob_meta, f"Missing prob_meta for unindexed dir {d} ({pc})"
        fname = prob_meta[pc][1]
        gh = dir_to_gh.get(d)
        if gh is not None:
            num = int(gh["number"])
            in_cc = cc["solutions"].get(str(num))
            st = f"Grade {in_cc['grade']}" if (in_cc and in_cc.get("grade")) else gh_status(gh)
            sub_link = f"[#{num}](https://github.com/OpenRSI-Foundation/physics-commons/issues/{num})"
        else:
            st = "No submission"
            sub_link = "—"
            print(f"  WARN: No GH issue found for {d}, inserting as No submission")
        summary = clean_readme_summary(d, pc)
        row_str = f"| [{pc}](problems/{d}/) | {summary} | {st} | {sub_link} |"
        add_by_field[fname].append((pc, d, st, sub_link, row_str))

    # Pass 1: update existing rows in INDEX.md
    cur_field = None
    in_indep = False
    status_changes: Counter[tuple[str, str]] = Counter()
    idx_md_cleaned = 0
    idx_math_cleaned = 0
    updated_idx_lines: list[str] = []

    for line in idx_lines:
        if line.startswith("### "):
            cur_field = line[4:].strip()
            in_indep = False
        elif line.startswith("## Independent checks"):
            cur_field = "Independent checks"
            in_indep = True

        if not in_indep and line.startswith("| ["):
            parts = re.split(r"(?<!\\)\|", line)
            if len(parts) == 6:
                c0, c1, c2, c3 = parts[1].strip(), parts[2].strip(), parts[3].strip(), parts[4].strip()
                c1_cleaned = c1
                if MD_LINK_RE.search(c1_cleaned):
                    c1_cleaned = unwrap_md_title(c1_cleaned).replace("|", "\\|")
                    idx_md_cleaned += 1
                if GFM_INLINE_MATH_RE.search(c1_cleaned):
                    c1_cleaned = normalize_gfm_math(c1_cleaned)
                    idx_math_cleaned += 1
                issues = [int(x) for x in re.findall(r"#(\d+)", c3)]
                m_dir = re.search(r"\(problems/([^)#]+?)/?\)", c0)
                dir_rel = extract_problem_rel(m_dir.group(1)) if m_dir else None
                if not issues and dir_rel and dir_rel in dir_to_gh:
                    gh = dir_to_gh[dir_rel]
                    num = int(gh["number"])
                    c3 = f"[#{num}](https://github.com/OpenRSI-Foundation/physics-commons/issues/{num})"
                    in_cc = cc["solutions"].get(str(num))
                    new_st = f"Grade {in_cc['grade']}" if (in_cc and in_cc.get("grade")) else gh_status(gh)
                    status_changes[(c2, new_st)] += 1
                    updated_idx_lines.append(f"| {c0} | {c1_cleaned} | {new_st} | {c3} |")
                    continue
                grades = []
                for iss in issues:
                    s = cc["solutions"].get(str(iss))
                    if s and s.get("grade"):
                        grades.append(f"Grade {s['grade']}")
                new_st = c2
                if grades:
                    new_st = sorted(grades, key=lambda g: STATUS_RANK.get(g, 99))[0]
                elif len(issues) == 1 and issues[0] in gh_by_num:
                    if c2 in ("Under review", "Changes requested", "Accepted"):
                        new_st = gh_status(gh_by_num[issues[0]])
                if new_st != c2 or c1_cleaned != c1:
                    if new_st != c2:
                        status_changes[(c2, new_st)] += 1
                    line = f"| {c0} | {c1_cleaned} | {new_st} | {c3} |"
        updated_idx_lines.append(line)

    print(
        f"INDEX.md existing-row status transitions: {dict(status_changes)} "
        f"| MD links cleaned: {idx_md_cleaned} | GFM math normalized: {idx_math_cleaned}"
    )

    # Pass 2: insert unindexed problems/ rows into each field's main table sorted by numeric PC-ID
    final_idx_lines: list[str] = []
    i = 0
    inserted_total = 0
    while i < len(updated_idx_lines):
        line = updated_idx_lines[i]
        final_idx_lines.append(line)
        if line.startswith("### "):
            fname = line[4:].strip()
            new_rows = add_by_field.get(fname, [])
            if new_rows:
                i += 1
                while i < len(updated_idx_lines) and not updated_idx_lines[i].startswith("| ["):
                    final_idx_lines.append(updated_idx_lines[i])
                    i += 1
                existing_table_rows: list[str] = []
                while i < len(updated_idx_lines) and updated_idx_lines[i].startswith("| ["):
                    existing_table_rows.append(updated_idx_lines[i])
                    i += 1
                merged = list(existing_table_rows)
                for pc, _d, _st, _sub_link, row_str in sorted(new_rows, key=lambda x: pc_sort_key(x[0])):
                    key_new = pc_sort_key(pc)
                    pos = len(merged)
                    for idx_pos, erow in enumerate(merged):
                        m = re.match(r"\|\s*\[([^\]]+)\]", erow)
                        if m:
                            ekey = pc_sort_key(m.group(1).split("/")[0].strip())
                            if ekey > key_new:
                                pos = idx_pos
                                break
                    merged.insert(pos, row_str)
                    inserted_total += 1
                final_idx_lines.extend(merged)
                continue
        i += 1

    assert inserted_total == len(unindexed_dirs), f"Inserted {inserted_total} != {len(unindexed_dirs)}"

    # Pass 3: insert newly graded external-repo entries (e.g. hmyuuu/OP) missing from INDEX.md
    indexed_issues_now: set[int] = set()
    in_indep_scan = False
    for line in final_idx_lines:
        if line.startswith("## Independent checks"):
            in_indep_scan = True
        elif line.startswith("### "):
            in_indep_scan = False
        elif not in_indep_scan and line.startswith("| ["):
            cols = [c.strip() for c in re.split(r"(?<!\\)\|", line.strip().strip("|"))]
            if len(cols) >= 4:
                indexed_issues_now.update(int(x) for x in re.findall(r"#(\d+)", cols[3]))

    ext_by_field: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for _k, s in sorted(union_sols.items(), key=lambda kv: kv[1]["issue"]):
        iss = int(s["issue"])
        if iss in indexed_issues_now:
            continue
        mats = (s.get("materials") or s.get("materials_original") or "").strip()
        if not mats.startswith("http"):
            continue
        if "github.com/QingyunQian/OpenProblemHunter/" in mats and "/problems/" in mats:
            continue
        pc = s["problem"]
        fname = prob_meta[pc][1]
        summary = clean_external_summary(s.get("result", ""), pc)
        sub_link = f"[#{iss}](https://github.com/OpenRSI-Foundation/physics-commons/issues/{iss})"
        row_str = f"| [{pc}]({mats}) | {summary} | {s['_status']} | {sub_link} |"
        ext_by_field[fname].append((pc, row_str))

    final_idx_lines, ext_inserted = insert_external_entries_into_index(final_idx_lines, ext_by_field)
    if ext_inserted:
        print(f"INDEX.md: inserted {ext_inserted} external-repo accepted rows")

    idx_path.write_text("\n".join(final_idx_lines) + "\n", encoding="utf-8")
    print(f"INDEX.md: inserted {inserted_total} new problems/ rows")

    # Build lookup from updated INDEX.md
    idx_new_text = idx_path.read_text(encoding="utf-8")
    iss_to_idx: dict[int, tuple[str, str, str, str, str]] = {}
    url_to_status_from_idx: dict[str, str] = {}
    cur_field = None
    in_indep = False
    for line in idx_new_text.splitlines():
        if line.startswith("### "):
            cur_field = line[4:].strip()
            in_indep = False
        elif line.startswith("## Independent checks"):
            cur_field = "Independent checks"
            in_indep = True
        elif not in_indep and line.startswith("| ["):
            cols = [c.strip() for c in re.split(r"(?<!\\)\|", line.strip().strip("|"))]
            if len(cols) >= 4:
                m = re.match(r"\[([^\]]+)\]\(([^)]+)\)", cols[0])
                assert m is not None
                lbl, target = m.group(1), m.group(2)
                issues = [int(x) for x in re.findall(r"#(\d+)", cols[3])]
                for iss in issues:
                    iss_to_idx[iss] = (cur_field or "", lbl, target, cols[1], cols[2])
                full_url = (
                    target.rstrip("/")
                    if target.startswith("http")
                    else ("https://github.com/QingyunQian/OpenProblemHunter/tree/main/" + target).rstrip("/")
                )
                url_to_status_from_idx[full_url] = cols[2]

    # ------------------------------------------------------------------
    # 2. UPDATE README.md
    # ------------------------------------------------------------------
    readme_path = REPO / "README.md"
    readme = readme_path.read_text(encoding="utf-8")

    readme, n1 = re.subn(
        r"https://img\.shields\.io/badge/accepted-\d+-2da44e\?style=flat-square",
        f"https://img.shields.io/badge/accepted-{total_accepted}-2da44e?style=flat-square",
        readme,
    )
    readme, n2 = re.subn(
        r"https://img\.shields\.io/badge/grade%20A-\d+-bf8700\?style=flat-square",
        f"https://img.shields.io/badge/grade%20A-{total_grade_a}-bf8700?style=flat-square",
        readme,
    )
    readme, n3 = re.subn(
        r"\*\*[\d,]+ accepted submissions\*\* \(\*\*[\d,]+ Grade A\*\*\) spanning \*\*[\d,]+ distinct open problems\*\*",
        f"**{total_accepted:,} accepted submissions** (**{total_grade_a:,} Grade A**) spanning **{total_problems:,} distinct open problems**",
        readme,
    )
    assert n1 == 1 and n2 == 1 and n3 == 1
    readme, nt = re.subn(
        r"\| \*\*Total\*\* \| \*\*19 fields\*\* \| \*\*[\d,]+\*\* \| \*\*[\d,]+\*\* \|",
        f"| **Total** | **19 fields** | **{total_accepted:,}** | **{total_grade_a:,}** |",
        readme,
    )
    assert nt == 1, f"README Total row matched {nt}"
    n_dirs = len(disk_dirs)
    bucket = (n_dirs // 50) * 50
    readme = re.sub(
        r"(\[`problems/`\]\(problems/\) \| Solution, partial-result, and review directories \()\d+\+( entries)",
        rf"\g<1>{bucket}+\g<2>",
        readme,
    )

    for fname in sorted(field19_acc.keys()):
        acc = field19_acc[fname]
        ga = field19_ga[fname]
        readme, nr = re.subn(
            rf"(\| \[{re.escape(fname)}\]\(#[^)]+\) \| )\d+( \| )\d+( \|)",
            rf"\g<1>{acc}\g<2>{ga}\g<3>",
            readme,
        )
        assert nr == 1, f"README table row for {fname} matched {nr}"
        readme, ns = re.subn(
            rf"(### {re.escape(fname)}\n\n)\d+ accepted, \d+ grade A\.",
            rf"\g<1>{acc} accepted, {ga} grade A.",
            readme,
        )
        assert ns == 1, f"README subtitle for {fname} matched {ns}"

    readme_path.write_text(readme, encoding="utf-8")
    print("README.md updated successfully")

    # ------------------------------------------------------------------
    # 3. UPDATE docs/data.js
    # ------------------------------------------------------------------
    data_path = REPO / "docs/data.js"
    raw = data_path.read_text(encoding="utf-8")
    m = re.search(r"^window\.RESULTS\s*=\s*(\{.*\})\s*;?\s*$", raw, re.S)
    assert m is not None
    data = json.loads(m.group(1))
    base = data.get("base", REPO_TREE_PREFIX)
    data["base"] = base

    def expand_url(u: str) -> str:
        return (u if u.startswith(("http://", "https://")) else base + u).rstrip("/")

    def compact_url(u: str) -> str:
        return u[len(base):] if u.startswith(base) else u

    url_to_key: dict[str, str] = {}
    id_to_key: dict[str, str] = {}
    url_to_items: dict[str, list[dict[str, Any]]] = defaultdict(list)
    existing_sub_order: dict[str, list[str]] = {}
    for f in data["fields"]:
        fk = f["key"]
        order: list[str] = []
        for item in f["all"]:
            u = expand_url(item["url"])
            item["url"] = compact_url(u)
            url_to_key[u] = fk
            url_to_items[u].append(item)
            id_to_key.setdefault(item["id"].split("/")[0].strip(), fk)
            if item["sub"] not in order:
                order.append(item["sub"])
        existing_sub_order[fk] = order

    data_status_updates = 0
    data_md_cleaned = 0
    data_math_cleaned = 0
    for f in data["fields"]:
        for item in f["all"]:
            txt = item.get("text", "")
            if MD_LINK_RE.search(txt):
                txt = unwrap_md_title(txt)
                data_md_cleaned += 1
            if GFM_INLINE_MATH_RE.search(txt):
                txt = normalize_gfm_math(txt)
                data_math_cleaned += 1
            item["text"] = txt
            u = expand_url(item["url"])
            if item["id"] == "PC-90252":
                if "1+sqrt(33)" in item["text"] or r"\sqrt{33}" in item["text"]:
                    target_st = "Grade B"
                elif "mu(6,4)" in item["text"] or r"\mu(6,4)" in item["text"]:
                    target_st = "Grade C"
                else:
                    raise AssertionError(f"Unexpected PC-90252 item: {item}")
            elif item["id"] == "PC-10476":
                target_st = "Grade B" if "hmyuuu/OP" in u else "Grade C"
            elif u in url_to_status_from_idx:
                target_st = url_to_status_from_idx[u]
            else:
                continue
            if target_st in ("Grade A", "Grade B", "Grade C", "Accepted") and item["status"] != target_st:
                item["status"] = target_st
                data_status_updates += 1

    for f in data["fields"]:
        for card in f["featured"]:
            u = expand_url(card["url"])
            card["url"] = compact_url(u)
            if u in url_to_status_from_idx and url_to_status_from_idx[u] in ("Grade A", "Grade B", "Grade C"):
                card["status"] = url_to_status_from_idx[u]

    def get_site_key(s: dict[str, Any]) -> str:
        iss = s["issue"]
        rec = iss_to_idx.get(iss)
        if rec:
            t = rec[2]
            u = (
                t.rstrip("/")
                if t.startswith("http")
                else (REPO_TREE_PREFIX + t).rstrip("/")
            )
            if u in url_to_key:
                return url_to_key[u]
        p = s["problem"]
        if p in id_to_key:
            return id_to_key[p]
        fname = prob_meta[p][1]
        if prob_meta[p][2] == "Packing & optimal configurations":
            return "pk"
        return DEFAULT_11[fname]

    field_by_key = {f["key"]: f for f in data["fields"]}
    added_to_data = 0
    for _k, s in sorted(union_sols.items(), key=lambda kv: kv[1]["issue"]):
        iss = s["issue"]
        rec = iss_to_idx.get(iss)
        assert rec is not None, f"Issue #{iss} ({s['problem']}) missing from updated INDEX.md!"
        t = rec[2]
        full_url = (
            t.rstrip("/")
            if t.startswith("http")
            else (REPO_TREE_PREFIX + t).rstrip("/")
        )
        if full_url in url_to_items:
            continue
        if iss in (2009, 2013, 2106):
            continue
        fk = get_site_key(s)
        fname, sub_raw = prob_meta[s["problem"]][1], prob_meta[s["problem"]][2]
        if sub_raw == "Other":
            sub_label = OTHER_SUB_LABEL[(fk, fname)]
        else:
            sub_label = SUB_ALIAS.get((fk, sub_raw), sub_raw)
        if sub_label not in existing_sub_order[fk]:
            print(f"  NOTE: Adding new subfield '{sub_label}' under '{fk}' ({fname})")
            insert_new_subfield(existing_sub_order, fk, fname, sub_label)
        new_item = {
            "id": s["problem"],
            "text": normalize_gfm_math(rec[3]),
            "status": s["_status"],
            "url": compact_url(full_url),
            "sub": sub_label,
        }
        field_by_key[fk]["all"].append(new_item)
        url_to_items[full_url].append(new_item)
        added_to_data += 1

    print(
        f"docs/data.js: updated {data_status_updates} statuses, inserted {added_to_data} new items "
        f"| MD links cleaned: {data_md_cleaned} | GFM math normalized: {data_math_cleaned}"
    )

    for f in data["fields"]:
        fk = f["key"]
        sub_pos = {sub: idx for idx, sub in enumerate(existing_sub_order[fk])}
        f["all"].sort(
            key=lambda item: (
                sub_pos[item["sub"]],
                STATUS_RANK.get(item["status"], 99),
                pc_sort_key(item["id"]),
                item["url"],
            )
        )
        seen_subs: set[str] = set()
        prev_sub = None
        for item in f["all"]:
            sb = item["sub"]
            if sb != prev_sub:
                assert sb not in seen_subs, f"Non-contiguous sub '{sb}' in field '{fk}'"
                seen_subs.add(sb)
                prev_sub = sb

    site_acc: Counter[str] = Counter()
    site_ga: Counter[str] = Counter()
    for s in union_sols.values():
        fk = get_site_key(s)
        site_acc[fk] += 1
        if s["_status"] == "Grade A":
            site_ga[fk] += 1

    data["total"] = total_accepted
    data["gradeA"] = total_grade_a
    data["problems"] = total_problems
    for f in data["fields"]:
        fk = f["key"]
        f["accepted"] = site_acc[fk]
        f["gradeA"] = site_ga[fk]

    assert sum(f["accepted"] for f in data["fields"]) == total_accepted
    assert sum(f["gradeA"] for f in data["fields"]) == total_grade_a

    trailing_nl = "\n" if raw.endswith("\n") else ""
    data_path.write_text(
        "window.RESULTS=" + json.dumps(data, ensure_ascii=False, separators=(",", ":")) + ";" + trailing_nl,
        encoding="utf-8",
    )
    print("docs/data.js updated successfully")

    # ------------------------------------------------------------------
    # 4. UPDATE docs/index.html problem count & OG card cache-buster
    # ------------------------------------------------------------------
    html_path = REPO / "docs/index.html"
    html = html_path.read_text(encoding="utf-8")
    new_html, nh = re.subn(
        r"a collection of [\d,]+ open physics problems\.",
        f"a collection of {live_problem_count:,} open physics problems.",
        html,
    )
    assert nh == 1, f"docs/index.html count regex matched {nh}"
    new_html, nv = re.subn(
        r"og-card\.png\?v=\d+",
        f"og-card.png?v={total_accepted}",
        new_html,
    )
    assert nv == 3, f"docs/index.html og-card.png?v= matched {nv}"
    html_path.write_text(new_html, encoding="utf-8")
    print(f"docs/index.html updated problem count -> {live_problem_count:,}")

    # ------------------------------------------------------------------
    # 5. UPDATE subdirectory README counts
    # ------------------------------------------------------------------
    update_subdir_readme_counts()

    print("\n=== 19-field totals ===")
    for fname in sorted(field19_acc):
        print(f"  {fname:24s}: {field19_acc[fname]:3d} accepted, {field19_ga[fname]:2d} Grade A")
    print("\n=== 11-field totals (docs/data.js) ===")
    for f in data["fields"]:
        print(
            f"  {f['key']:4s}: accepted={f['accepted']:3d}, gradeA={f['gradeA']:2d}, "
            f"all={len(f['all']):3d}, featured={len(f['featured'])}"
        )


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    now = datetime.now(timezone.utc)
    default_date = f"{now.day} {now.strftime('%B %Y')}"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=None,
        help="Directory to store/reuse fetched JSON files (defaults to a temporary directory).",
    )
    parser.add_argument(
        "--no-fetch",
        action="store_true",
        help="Use existing JSON files in --cache-dir without network requests.",
    )
    parser.add_argument(
        "--date",
        default=default_date,
        help=f"Date string for INDEX.md header (default: {default_date!r}).",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.no_fetch:
        if args.cache_dir is None:
            raise SystemExit("--no-fetch requires --cache-dir")
        sync_all(args.cache_dir.resolve(), fetch=False, date_str=args.date)
    elif args.cache_dir is not None:
        args.cache_dir.mkdir(parents=True, exist_ok=True)
        sync_all(args.cache_dir.resolve(), fetch=True, date_str=args.date)
    else:
        with tempfile.TemporaryDirectory(prefix="oph-sync-") as tmp:
            sync_all(Path(tmp), fetch=True, date_str=args.date)
    return 0


if __name__ == "__main__":
    sys.exit(main())
