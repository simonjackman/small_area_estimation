# Handoff: working on this project from another machine

What this machine provides that the repository does not, and how to render and publish.
The state of the analysis, the paper and the slides is in `AGENTS.md`; this file covers setup
and syncing only. Written 7 December 2026 on the laptop (Apple silicon, `arm64`).

## Syncing: git and iCloud

- The project sits in `~/Documents/Projects/oz/small_area_estimation`, which iCloud syncs,
  `.git` included. The remote is https://github.com/simonjackman/small_area_estimation (`main`).
- **Treat GitHub as the source of truth.** Before starting on another machine: let iCloud finish
  syncing, then `git status` and `git pull`. Before leaving a machine: commit and push.
- Do not have the project open on two machines at once. iCloud resolves clashes by writing
  duplicates with a " 2" suffix (four such files and folders were cleared out on 7 December).
  To list any new ones: `find . -name '* [0-9]' -o -name '* [0-9].*'`.
- If `git status` reports a damaged repository or unexpected changes after a sync, a fresh
  `git clone` outside iCloud is the fallback, with the untracked inputs below copied across.

## Inputs that are not in git

All of these are gitignored and reach another machine only through iCloud. They may arrive as
placeholders that have to be downloaded before use.

| Path | What | Needed for |
|------|------|------------|
| `css`, `js`, `analysis/sa1/css`, `analysis/sa1/js` | Symlinks to `/Users/jackman/.R/css` and `/Users/jackman/.R/js` | Rendering either document |
| `data` | Symlink to `../2022/results/data` (about 53 MB) | Rendering either document |
| `common_data` | Symlink to `../data` (about 33 GB; Census and elections files) | Rendering the paper; `build_reported_summaries.R` |
| `analysis/sa1/mcem/gibbs_real/` | Gibbs chains (about 2.2 GB) | Rebuilding the `reported_*.rds` summaries only |

- **`~/.R` is outside iCloud.** The `css` and `js` symlinks are absolute paths under
  `/Users/jackman`, so the other machine needs the same username and a copy of `~/.R/css` and
  `~/.R/js`. The project's `_quarto.yml` uses `css/source_code_pro.css` and `js/external_load.js`;
  the slides use `css/custom_reveal.scss`.
- `data` and `common_data` are relative symlinks to sibling folders of the project, so those
  folders must sit in the same place relative to it.
- The summaries both documents read (`analysis/sa1/mcem/reported_*.rds`,
  `analysis/sa1/model_data_bundle_reported.rds`) are tracked, so the chains are not needed
  unless a fit changes.

## Software

- Quarto 1.11.9; R 4.7 (development build on the laptop).
- R packages used by the paper, the slides and the build script: tidyverse (dplyr, tidyr,
  ggplot2, forcats), here, sf, knitr, kableExtra, scales, patchwork, mgcv, janitor, jsonlite,
  geojsonsf, geojsonio, fst, posterior, showtext, systemfonts. The Stan models also need
  `cmdstanr` and CmdStan, which the laptop does not have.
- TeX Live 2026 at `/Library/TeX/texbin` (not on the default `PATH`; the commands below add it),
  with the `plex` and `newcomputermodern` packages: the PDF loads IBM Plex Sans and
  `NewCM10-Regular.otf` from TeX Live by file name.
- Fonts installed on the system: GuardianTextEgyptian (PDF body text; in `~/Library/Fonts`),
  Fira Code (PDF monospace), Source Sans Pro (slides prefer the installed copy and fall back
  to the embedded one).
- Google Chrome, for checking renders headlessly.

## Compiled code

The shared libraries are tracked but built for `arm64` macOS: `analysis/sa1/mcem/table_swap.so`
(the Gibbs sampler) and those under `analysis/sa1/SamplingTables/`. On a different architecture
rebuild with `R CMD SHLIB`, for example `R CMD SHLIB analysis/sa1/mcem/table_swap.c`. They are
needed to run samplers, not to render. The untracked Stan binaries in `analysis/sa1/`
(`mv_model`, `teal_model`, ...) were built elsewhere and are not portable.

## Render and publish checklist

1. `git pull`, and check that `css`, `js`, `data` and `common_data` resolve (`ls css/ data/`).
2. Save open editor buffers: `quarto` reads the files on disk.
3. Slides, from the project root (about 30 seconds):
   `quarto render analysis/sa1/slides/sa1_slides.qmd`
4. Paper, from `analysis/sa1` (about 1 minute for HTML, 2 for PDF):
   `quarto render sa1.qmd --to html`
   `PATH="/Library/TeX/texbin:$PATH" quarto render sa1.qmd --to pdf`
5. Check the output. Serve the output folder over HTTP on a free port (8765 is taken on the
   laptop) and screenshot with headless Chrome; add a changing query string to avoid a cached
   copy. `AGENTS.md` has the details, including how to pin a figure in the long HTML paper.
6. Publish (each command re-renders first):
   - slides, from the project root:
     `quarto publish netlify analysis/sa1/slides/sa1_slides.qmd --no-prompt --no-browser`
     -> https://jackman-asqps2026.netlify.app
   - paper, from `analysis/sa1`:
     `PATH="/Library/TeX/texbin:$PATH" quarto publish netlify sa1.qmd --no-prompt --no-browser`
     -> https://jackman-sa1.netlify.app
7. Commit and push. The paper's publish re-renders the tracked PDF, so commit it too.

**Netlify on a new machine.** The publish records (`_publish.yml` beside each document) are in
git, but the access token is stored per machine. Run the first publish there without
`--no-prompt` to authorise; after that the commands above work unattended.

**If the fit changes.** Run `Rscript analysis/sa1/mcem/build_reported_summaries.R` (about
2 minutes; needs the chains and `common_data`) before rendering. Some numbers are hard-coded in
the text of both documents; `AGENTS.md` lists them.

## What does not travel

- The assistant conversation: `AGENTS.md` and this file are the only memory carried across.
- Scratch directories under `/tmp`, including pre-edit copies of the paper and slides.
- Running jobs, `quarto preview` servers and R sessions.
- Unsaved editor buffers.
