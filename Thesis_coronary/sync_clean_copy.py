"""Rebuild the clean copy of the thesis from Thesis_coronary.

Thesis_coronary is the only source. The clean copy
(../Thesis_A_Longitudinal_Study_of_Coronary_Geometry_and_Obstructive_Plaque, its own git repository, uploaded to
Overleaf) holds the same text with three differences:
- only the .tex files that main.tex reaches through \\input or \\include,
- each of them without any comment: comment-only lines dropped, a comment after code cut to a bare % (user, 2026-12-21),
- refs.bib with only the cited entries, and only the figures the text includes, plus figures/.

    python sync_clean_copy.py           # write the clean copy
    python sync_clean_copy.py --check   # list what would change, write nothing (exit 1 if anything would)
"""
import argparse
import re
import shutil
import sys
from pathlib import Path

SRC = Path(__file__).resolve().parent
DST = SRC.parent / "Thesis_A_Longitudinal_Study_of_Coronary_Geometry_and_Obstructive_Plaque"
KEEP = {".git", ".gitignore", "main.pdf"}  # owned by the clean copy itself
GRAPHIC_EXT = ["", ".pdf", ".png", ".jpg", ".jpeg"]
EXTERNAL = {"dtu_logo.pdf"}  # found by LaTeX outside the thesis folder


def strip_comments(text):
    return "\n".join(re.sub(r"(?<!\\)%.*", "", line) for line in text.splitlines())


def strip_header(text):
    lines = text.splitlines(keepends=True)
    i = 0
    while i < len(lines) and (not lines[i].strip() or lines[i].lstrip().startswith("%")):
        i += 1
    return "".join(lines[i:]).rstrip("\n") + "\n"


def strip_comment_lines(text):
    """Drop every line that holds only a comment and every comment after code, and close the blank lines left
    doubled."""
    lines = [
        # after a space the comment goes with its %; right after code the % stays (no space at the line end)
        re.sub(r"(?<!\\)%.*", "%", re.sub(r"(?<=\s)(?<!\\)%.*", "", line)).rstrip()
        for line in text.splitlines()
        if not line.lstrip().startswith("%")
    ]
    return re.sub(r"\n{3,}", "\n\n", "\n".join(lines)).rstrip("\n") + "\n"


def tex_files():
    """The .tex files main.tex reaches, in reading order."""
    found, todo = [], [Path("main.tex")]
    while todo:
        rel = todo.pop(0)
        if rel in found or not (SRC / rel).exists():
            continue
        found.append(rel)
        body = strip_comments((SRC / rel).read_text())
        for name in re.findall(r"\\(?:input|include)\{([^}]+)\}", body):
            todo.append(Path(name if name.endswith(".tex") else name + ".tex"))
    return found


def graphics(texts):
    files = {p.relative_to(SRC) for p in (SRC / "figures").glob("*") if p.is_file()}
    for body in texts:
        names = re.findall(r"\\includegraphics\*?(?:\[[^\]]*\])?\{([^}]+)\}", body)
        # \resultfigure[width]{real}{mock} shows the real file if it exists, else the mock.
        for real, mock in re.findall(r"\\resultfigure(?:\[[^\]]*\])?\{([^}]+)\}\{([^}]+)\}", body):
            names.append(real if (SRC / real).is_file() else mock)
        for name in names:
            if name.startswith("\\") or "#" in name or name in EXTERNAL:
                continue
            for base in (SRC, SRC / "figures"):
                hit = next((base / (name + e) for e in GRAPHIC_EXT if (base / (name + e)).is_file()), None)
                if hit:
                    files.add(hit.relative_to(SRC))
                    break
            else:
                print(f"warning: figure not found: {name}")
    return files


def bibliography(texts):
    keys = set()
    for body in texts:
        for group in re.findall(r"\\[A-Za-z]*cite[A-Za-z]*\*?(?:\[[^\]]*\])*\{([^}]+)\}", body):
            keys.update(k.strip() for k in group.split(","))
    bib = (SRC / "refs.bib").read_text()
    entries = re.findall(r"(@\w+\{([^,\s]+),.*?\n\}\s*?\n)", bib + "\n", re.S)
    kept = [e.strip() for e, k in entries if k in keys]
    missing = keys - {k for _, k in entries}
    for k in sorted(missing):
        print(f"warning: cited but not in refs.bib: {k}")
    return "\n\n".join(kept) + "\n"


def build():
    """{relative path: bytes} of the clean copy."""
    out = {}
    texts = []
    for rel in tex_files():
        raw = (SRC / rel).read_text()
        texts.append(strip_comments(raw))
        out[rel] = strip_comment_lines(strip_header(raw)).encode()
    out[Path("refs.bib")] = bibliography(texts).encode()
    for rel in graphics(texts):
        out[rel] = (SRC / rel).read_bytes()
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()

    want = build()
    have = {
        p.relative_to(DST)
        for p in DST.rglob("*")
        if p.is_file() and p.relative_to(DST).parts[0] not in KEEP and p.name != ".DS_Store"
    }
    changed = [r for r in sorted(want) if not (DST / r).is_file() or (DST / r).read_bytes() != want[r]]
    removed = sorted(have - set(want))
    for r in changed:
        print(("update " if (DST / r).exists() else "add    ") + str(r))
    for r in removed:
        print(f"remove {r}")
    if not changed and not removed:
        print("clean copy is in line with Thesis_coronary")
    if args.check:
        sys.exit(1 if changed or removed else 0)

    for r in changed:
        (DST / r).parent.mkdir(parents=True, exist_ok=True)
        (DST / r).write_bytes(want[r])
    for r in removed:
        (DST / r).unlink()
    for d in sorted((p for p in DST.rglob("*") if p.is_dir() and ".git" not in p.parts), reverse=True):
        if not any(d.iterdir()):
            d.rmdir()


if __name__ == "__main__":
    main()
