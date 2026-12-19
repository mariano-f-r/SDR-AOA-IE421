#!/usr/bin/env python3
"""Fetch NTIA's Irregular Terrain Model (Longley-Rice) into third_party/itm.

Downloads the reference implementation (https://github.com/NTIA/itm) at a pinned commit
and applies two small portability edits, recorded in third_party/itm/NOTICE_CHANGES.txt
as the NTIA license asks of modified copies:
  1. #include "..\\include\\X.h"  ->  #include "../include/X.h"   (backslashes -> slashes)
  2. DLLEXPORT only uses __declspec(dllexport) on Windows.

usage: python scripts/fetch_itm.py [destination]        (default: <repo>/third_party/itm)
"""
import datetime
import io
import pathlib
import re
import sys
import urllib.request
import zipfile

COMMIT = "62168e686e8af4a234cf3f8067d80b543a5d52ef"
URL = f"https://codeload.github.com/NTIA/itm/zip/{COMMIT}"
KEEP_PREFIXES = ("include/", "src/")
KEEP_FILES = {"LICENSE.md", "README.md", "area.csv", "p2p.csv"}

DLLEXPORT_OLD = 'extern "C" __declspec(dllexport)'
DLLEXPORT_NEW = ('#ifdef _WIN32\n#define DLLEXPORT extern "C" __declspec(dllexport)\n'
                 '#else\n#define DLLEXPORT extern "C"\n#endif')


def main() -> int:
    repo = pathlib.Path(__file__).resolve().parent.parent
    dest = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else repo / "third_party" / "itm"
    print(f"Downloading {URL}")
    with urllib.request.urlopen(URL, timeout=60) as resp:
        data = resp.read()
    zf = zipfile.ZipFile(io.BytesIO(data))
    root = zf.namelist()[0].split("/")[0]

    n_files = n_inc = 0
    for name in zf.namelist():
        rel = name[len(root) + 1:]
        if not rel or name.endswith("/"):
            continue
        if not (rel in KEEP_FILES or rel.startswith(KEEP_PREFIXES)):
            continue
        out = dest / rel
        out.parent.mkdir(parents=True, exist_ok=True)
        raw = zf.read(name)
        if rel.endswith((".cpp", ".h")):
            text = raw.decode("utf-8", errors="replace")
            lines = text.splitlines(keepends=True)
            for i, line in enumerate(lines):
                if line.lstrip().startswith("#include") and "\\" in line:
                    lines[i] = line.replace("\\", "/")
                    n_inc += 1
            text = "".join(lines)
            if rel == "include/itm.h":
                text = re.sub(r'#define DLLEXPORT extern "C" __declspec\(dllexport\)',
                              DLLEXPORT_NEW, text)
                if DLLEXPORT_NEW not in text:
                    print("warning: DLLEXPORT definition not found in itm.h", file=sys.stderr)
            raw = text.encode("utf-8")
        out.write_bytes(raw)
        n_files += 1

    (dest / "NOTICE_CHANGES.txt").write_text(
        "This directory holds the NTIA Irregular Terrain Model (ITM), https://github.com/NTIA/itm,\n"
        f"commit {COMMIT}, developed by employees of the National Telecommunications and\n"
        "Information Administration (NTIA); see LICENSE.md.\n\n"
        f"Modified {datetime.date.today().isoformat()} by scripts/fetch_itm.py (portability only):\n"
        "  - backslashes in #include paths replaced with forward slashes\n"
        "  - DLLEXPORT uses __declspec(dllexport) only when _WIN32 is defined\n"
        "No algorithmic changes.\n")
    print(f"Wrote {n_files} files to {dest} ({n_inc} #include lines normalized)")
    return 0


if __name__ == "__main__":
    sys.exit(main())