# V10.16 volume assembly utilities

These two Python utilities belong to the separate V10.16 manuscript package. The [numerical calculations](../Numerical_controls/README.md) run independently of both utilities and require no manuscript files.

- [build_complete.py](build_complete.py) expands and compiles each project. It uses the accepted arithmetic, vortex and finite-slab PDFs when those projects are unchanged.
- [merge_volume.py](merge_volume.py) assembles the six papers, resolves links between papers and checks bookmarks, link destinations, page text and rendered pages.

## Run in the full manuscript package

Use Python 3.10 or later, pdfLaTeX, Biber and the TeX packages required by each manuscript. Place this directory alongside the matching `Overleaf/` and `Papers/` directories in a fresh copy of the complete V10.16 package, outside the Git checkout. The repository omits the editable projects and retains the V10.15 reading collection.

From the root of that package, run

```sh
python3 -m pip install -r Rebuild_complete/requirements.txt
python3 Rebuild_complete/build_complete.py
```

The first run creates `Sources/`. Subsequent runs reuse existing projects there. The combined volume, per-paper builds, page origins and verification report are written to `Rebuilt/`. Use a fresh directory for an independent reproduction.
