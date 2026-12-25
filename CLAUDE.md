# CLAUDE.md

**CharmFitter**: a global fit of charm-quark mixing and CP-violation measurements, built on
[GammaCombo](https://gammacombo.github.io) (LHCb C++/RooFit framework for frequentist combinations). See `README.md` for
the physics references.

This repo is only a "combiner module" (PDFs, parameters, configs, plotting scripts). It **does not build standalone**: it
must sit in the `charm-fitter/` directory of a GammaCombo checkout (branch `charm-fitter`), which provides the engine in
`core/`. If the parent checkout is missing, ask where it is instead of working around it.

## Public and private code

Developed on the private CERN GitLab project `tpajero/charm-fitter` (`origin`). Only `main` is public, mirrored to GitHub,
where it is read-only.
- **Never push to GitHub a branch containing preliminary LHCb results**, nor copy them into the parent repo: both are
  public.
- Everything merged into `main` becomes public, commit messages included. Changes go through GitLab merge requests, with
  the commits squashed. See `CONTRIBUTING.md`.

## Build and run

From the root of the parent repo (on CVMFS machines, first `source scripts/setup-env-cvmfs.sh`):

```bash
cmake -B build && cmake --build build -j <n-cores> && cmake --install build   # binaries go to charm-fitter/bin/
python -m pip install -e . -e charm-fitter   # in a venv made with --system-site-packages; "." is gc_core
```

From the root of this repo:

```bash
bin/charm-combo -c 13 --rescan   # main combiner; the IDs are defined in main/charm-combo.cpp
bin/ws-combo -c 300 --rescan     # D0->Kpi WS/RS only; separate IDs, in main/ws-combo.cpp
# Usual way to run the scans and plot them with Matplotlib
python scripts/charm-combo.py --config config/charm-combo/plotting/WA-2026-11.py -a all --rescan
python scripts/ws-combo.py    --config config/ws-combo/plotting/2024.py -a all --rescan
```

- `charm-combo` handles the options for hypotheses and parametrisations (`--dy-fsc`, `--acp`, `--mix`, `--dcs-cpv`; see
  `-h`) itself, and strips them before calling `GammaComboEngine`. They are encoded in the names of the combiner and of the
  output files: `<combiner>_<dy_fsc>-dyfsc_<acp>_<mix>[_dcs-cpv]`.
- `BLUE/` is separate from the combiner: averages of single observables with the vendored BLUE library, e.g.
  `bin/BLUE/dy -h` and `python BLUE/scripts/dy.py -c wa-2024 --fs all`.
- All output goes to `plots/`, which is not tracked by git.

## Checks

- Run `pre-commit run --all-files` before committing.
- There are no unit tests, and CI only checks that everything runs, not the results. When changing PDFs or parameters,
  **run the fits before and after the change and compare the results**.
- The CI build and test jobs are defined in `ci/charm-tests.yml` of the parent repo, included from GitHub: change them
  there. They use the public core, so if a change needs new features of core, merge those first (or set `CORE_REF`).
- The jobs run in this project so that private branches stay private: don't bring back a trigger of the
  `gammacombo/core` pipeline for GitLab branches. Jobs need a `rules:` section to run in merge request pipelines.

## Conventions

- Each measurement is a pair `include/PDF_<Name>.h` + `src/PDF_<Name>.cpp`, deriving from `PDF_Charm`. All share the
  parameters in `CharmParameters`, and the parametrisation enums and formulas in `CharmUtils`.
- In `main/charm-combo.cpp`, PDFs are registered with `gc.addPdf`, with IDs grouped by measurement. Each world average is
  cloned from the previous one with `gc.cloneCombiner`, then modified with `addPdf`/`delPdf`/`replacePdf`.
- To plot a new combination, add a config file in `config/charm-combo/plotting/` (e.g. from `WA-2026-11.py`) and the
  starting values of the fit in `config/charm-combo/start/`. Don't special-case it in `utils.py`.
- `src/charm_fitter/`: `utils.py` has the classes used by the config files and the scan and plotting logic; `config.py` the
  parameter titles and ranges, and the settings shared by the configs; `blue.py` the helpers for BLUE. Generic plotting
  tools belong in the parent's `gc_core` instead.
