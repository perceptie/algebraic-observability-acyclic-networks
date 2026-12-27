# Figures for Extremal path counts and rigidity in partially observed series-parallel networks

The article uses Figures 1–6 and the supplement uses Figures S1–S8 (edition of 24 December 2026). The [manifest](figures.tsv) lists the file name and SHA-256 of each single-page vector PDF placed at the full text width of 468 TeX points (164.49 mm).

## Rebuild offline

Use Python 3.12 with assertions enabled, the packages listed in [requirements.txt](requirements.txt), and TeX Live 2026 (`pdfTeX`, TikZ, PGFPlots in compatibility mode 1.18, Times/NimbusRomNo9L, `newtxmath` and Latin Modern Typewriter). Choose an output directory outside `figure_sources/` that does not exist yet.

```sh
python3 -B figure_sources/checks/verify_inputs.py
python3 -B figure_sources/build.py --trace --out rebuilt
python3 -B figure_sources/checks/verify.py rebuilt
```

The first command verifies all eight plotting data extracts under `JCAM/data/` against the frozen records in `checks/raw/` (which match `experiments/results/` and `code/window_errors.csv` byte for byte). The second rebuilds all 14 vector PDFs and 300 dpi RGB PNGs into `rebuilt/` without retiming any algorithms (`--trace` also writes generated TeX sources, build logs and geometry tables). The third checks the rebuilt PDFs and PNGs against [checks/reference.sha256](checks/reference.sha256). Different TeX or font installations can alter PDF bytes; in that case run the geometry and readability checks below:

```sh
python3 -B figure_sources/checks/measure.py rebuilt > measure.json
python3 -B figure_sources/checks/contrast.py rebuilt > contrast.json
python3 -B figure_sources/checks/coordinates.py rebuilt axes
```

To rebuild a subset of figures (case-sensitive), pass `--fig`, for example:

```sh
python3 -B figure_sources/build.py --fig 1 S8 --trace --out preview
```

## Figure scripts and sources

| Figure | Master ID | Script | Input or construction | Delivered PDF |
| --- | --- | --- | --- | --- |
| 1 | JCAM-01 | [JCAM/fig01.py](JCAM/fig01.py) | Monitored path enumeration through radius two | `figures/fig01_paths.pdf` |
| 2 | JCAM-02 | [JCAM/fig02.py](JCAM/fig02.py) | Exact split evaluation at \(b=K+2\) | `figures/fig02_split.pdf` |
| 3 | JCAM-03 | [JCAM/fig03.py](JCAM/fig03.py) | Polynomial expansion and cumulative degree differences | `figures/fig03_layers.pdf` |
| 4 | JCAM-04 | [JCAM/fig04.py](JCAM/fig04.py) | E3 phase grid and exact thirds (`JCAM/data/phase.json`) | `figures/fig04_limits.pdf` |
| 5 | JCAM-05 | [JCAM/fig05.py](JCAM/fig05.py) | E8 high-precision saddle errors (`JCAM/data/saddle.json`) | `figures/fig05_lattice.pdf` |
| 6 | JCAM-06 | [JCAM/fig06.py](JCAM/fig06.py) | E6 certification recall (`JCAM/data/ladder.json`) | `figures/fig06_information.pdf` |
| S1 | JCAM-S1 | [JCAM/figS1.py](JCAM/figS1.py) | Explicit singleton and joint multiplicity examples | `figures/figS1_support.pdf` |
| S2 | JCAM-S2 | [JCAM/figS2.py](JCAM/figS2.py) | E3/E8 transition window errors (`phase.json`, `finite.json`) | `figures/figS2_windows.pdf` |
| S3 | JCAM-S3 | [JCAM/figS3.py](JCAM/figS3.py) | E3/E8 distance-layer crossings (`JCAM/data/cross.json`) | `figures/figS3_layers.pdf` |
| S4 | JCAM-S4 | [JCAM/figS4.py](JCAM/figS4.py) | E8 frontier enumeration scaling (`JCAM/data/states.json`) | `figures/figS4_states.pdf` |
| S5 | JCAM-S5 | [JCAM/figS5.py](JCAM/figS5.py) | E1/E5 tree repair and index timings (`JCAM/data/tree.json`) | `figures/figS5_trees.pdf` |
| S6 | JCAM-S6 | [JCAM/figS6.py](JCAM/figS6.py) | Monitored and hidden chord constructions | `figures/figS6_chords.pdf` |
| S7 | JCAM-S7 | [JCAM/figS7.py](JCAM/figS7.py) | Interval chains and planar spine port order | `figures/figS7_spine.pdf` |
| S8 | JCAM-S8 | [JCAM/figS8.py](JCAM/figS8.py) | E7 paired backbone solver comparison (`JCAM/data/backbone.json`) | `figures/figS8_backbone.pdf` |

[inputs.sha256](inputs.sha256) locks all plotting data extracts, raw records and the included `elsarticle.cls`. [plate.tex](plate.tex), [plates.py](plates.py), [render.py](render.py), [JCAM/style.tex](JCAM/style.tex) and [JCAM/links.py](JCAM/links.py) control shared typography, layout, color roles and compilation. The bundled `classes/elsarticle.cls` retains its LaTeX Project Public License notice.
