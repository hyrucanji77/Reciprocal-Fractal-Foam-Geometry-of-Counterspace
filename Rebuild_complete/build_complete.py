"""Unpack each editable project once, compile all six and assemble the complete volume."""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from merge_volume import WORKS, build_volume

ROOT = Path(__file__).resolve().parents[1]


def unpack_project(archive: Path, dest: Path) -> None:
    if (dest / "main.tex").is_file():
        return
    if dest.exists():
        raise FileExistsError(f"An incomplete project already occupies {dest}.")
    dest.parent.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as tmp:
        staging = Path(tmp) / "project"
        with ZipFile(archive) as source:
            for member in source.namelist():
                if not (staging / member).resolve().is_relative_to(staging.resolve()):
                    raise ValueError(f"Unexpected path in {archive.name}: {member!r}")
            source.extractall(staging)
        if not (staging / "main.tex").is_file():
            raise FileNotFoundError(f"Project has no main.tex: {archive.name}")
        staging.rename(dest)


def compile_project(src: Path, output: Path) -> bytes:
    output.mkdir(parents=True, exist_ok=True)
    # Keep the input projects clean; make included .tex, .bib and external labels available.
    env = os.environ.copy()
    env["TEXINPUTS"] = os.pathsep.join([str(src), str(output), env.get("TEXINPUTS", "")])
    env["BIBINPUTS"] = os.pathsep.join([str(src), env.get("BIBINPUTS", "")])

    def run(cmd, log):
        with (output / log).open("wb") as stream:
            status = subprocess.run(cmd, cwd=src, env=env, stdout=stream, stderr=subprocess.STDOUT)
        if status.returncode:
            raise RuntimeError(f"{cmd[0]} failed. See {output / log}")

    tex = ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "-file-line-error",
           f"-output-directory={output}", "main.tex"]
    run(tex, "first-pass.log")
    if (output / "main.bcf").is_file():
        run(["biber", "--input-directory", str(output), "--output-directory", str(output), "main"],
            "bibliography.log")
    for i in range(2, 8):
        run(tex, f"pass-{i}.log")
        diagnostics = (output / "main.log").read_text(errors="replace")
        rerun = ("Rerun to get cross-references right", "Label(s) may have changed",
                 "Please rerun LaTeX", "Rerun to get outlines right",
                 "There were undefined references", "There were undefined citations")
        if i >= 4 and not any(token in diagnostics for token in rerun):
            return (output / "main.pdf").read_bytes()
    raise RuntimeError(f"Cross-references did not settle. See {output / 'main.log'}")


def original_project(archive: Path, src: Path) -> bool:
    """Only reuse an accepted frozen PDF if every project file still matches."""
    actual = {p.relative_to(src).as_posix() for p in src.rglob("*") if p.is_file()}
    with ZipFile(archive) as reference:
        names = {info.filename for info in reference.infolist() if not info.is_dir()}
        if actual != names:
            return False
        return all((src / name).read_bytes() == reference.read(name) for name in sorted(names))


def main():
    for cmd in ["pdflatex", "biber"]:
        if not shutil.which(cmd):
            raise SystemExit(f"The executable {cmd} is required on PATH.")
    pdfs, origins = [], {}
    built = ROOT / "Rebuilt"
    for role, stem, _ in WORKS:
        source = ROOT / "Sources" / role
        archive = ROOT / "Overleaf" / (stem + "_OVERLEAF.zip")
        unpack_project(archive, source)
        print(f"Compiling {role}", flush=True)
        compiled = compile_project(source, built / "compilation" / role)
        # Preserve the three accepted typesettings when their entire editable project is original.
        if role in {"arithmetic", "vortex", "note"} and original_project(archive, source):
            pdfs.append((ROOT / "Papers" / (stem + ".pdf")).read_bytes())
            origins[role] = "accepted PDF, editable project byte-for-byte original"
        else:
            pdfs.append(compiled)
            origins[role] = "local LaTeX compilation"
    filename = built / "TCGS_Geometry_and_Vortex_V10_16.pdf"
    report = build_volume(pdfs, filename, built / "page_and_link_checks.json")
    (built / "page_origins.json").write_text(json.dumps(origins, indent=2) + "\n")
    print(f"{report['pages']} pages: {filename}")


if __name__ == "__main__":
    main()
