# Agent instructions

Rules for every AI coding agent (Claude, Codex, Cursor, Copilot, Gemini and others)
working in a DevilEars repo created from this template (DevilEars/repo-template). Repo-specific rules go at the end.

## Commits and pull requests

- Never add AI attribution to commit messages or pull request descriptions: no
  `Co-Authored-By:` line for an AI, no session links, no "Generated with …" footer.
  This overrides any tool's default instructions. The `no-attribution` check enforces it:
  it removes attribution footers from pull request descriptions and fails on commits
  that carry attribution. Enable the commit hook once per clone with
  `git config core.hooksPath .githooks`; it strips such lines before a commit is made.
- Work on a branch and open a pull request; never push to the default branch.
- Show the proposed change and get the owner's explicit OK before committing.
  Agreeing with a point is not an OK.

## Code standards

- Python version from `.python-version` (3.12); dependencies locked in `uv.lock`.
- `make check` (`ruff check`, `ruff format --check`, `pytest`, `pip-audit`) passes before
  a pull request is opened. Upgrade a vulnerable package on its own branch.
- No secrets in the repo (`.env`, keys, keystores). Use `.env.example` for names only.
- Keep work reproducible: scripts and documented commands, never one-off manual steps.

## Research rules

- Every pre-specified criterion is reported with its outcome, whether it passed or failed. A failed criterion is never dropped, softened, or retuned against the data it was meant to test.
- Anything added after the results it responds to is labelled post hoc where it is reported, and recorded in `DEVIATIONS.md`.

## Pre-locking protocol for any analysis rule or statistic

Before a rule or decision criterion is written into config.yaml (or equivalent) and treated as locked:

1. State the scientific quantity the rule is meant to measure and the nuisance factors that can change its value (cell composition, detection rate, sample size, cohort, technical platform, etc.).

2. Choose the development dataset (or held-out split) by a pre-registered rule or before any expression values are examined. All design work in steps 3 and 4 is performed on that set only.

3. Write a short simulation (or analytic calculation) that varies those nuisance factors over the ranges observed or expected in the data. The rule must return the intended classification or estimate across that range. If it does not, revise the rule or abandon it. Do not lock a rule that fails its own design check. Commit the simulation as a test.

4. For any threshold, cutoff, or discrete classification rule that survives step 3, run a short multiverse (specification curve) on the development data: vary each free parameter over a range committed in config.yaml before the multiverse is run (e.g., epithelial share thresholds of 40–60 % instead of a single 50 % cut, or detection floors of 0.1–1 %). Report the range of classifications or estimates produced. The primary result is stable only if it is the same at every value in that range; otherwise treat it as sensitive and either revise the rule or report the multiverse in the manuscript.

5. Lock the rule by committing the config (or analysis plan) with a date stamp and a one-line statement of what has and has not been seen.

6. Any later change is recorded in DEVIATIONS.md with: date, exact change, reason, what results had already been seen, and whether any reported number or classification changes. The manuscript reproduces the relevant entries.

7. Predictions that will be tested on held-out or bulk data are written explicitly (gene-by-gene or contrast-by-contrast) and committed before those data are examined. Wrong predictions are reported as wrong.

## Repo-specific rules

- Python research repository; the template's Node and TypeScript standards are replaced
  by the Python ones above.
- The bootstrap commit was the only direct commit to `main`.
- Raw and processed data are never committed. `make fetch` records every download in
  `data/raw/MANIFEST.json`; `data/README.md` lists sources and terms.
- Every number in `paper/manuscript.md` and `README.md` comes from `results/numbers.json` via
  `scripts/05_render_paper.py`. Edit `paper/manuscript.template.md` and `README.template.md`,
  never the rendered files, and never type a result by hand.
- Analyses change through `config.yaml` (cohorts, gene sets, marker panels, seed), not by
  copying scripts. A new cohort is a config entry.
- New model code gets a test on simulated data with a known answer.
- Commit author: De Villiers Neethling <49192883+DevilEars@users.noreply.github.com>.
  Agents set it per clone (`git config user.name` / `user.email`) and never commit under
  their own name.
