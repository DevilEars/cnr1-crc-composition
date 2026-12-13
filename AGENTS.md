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
- Before committing, summarise the proposed change and get the owner's explicit OK:
  `git diff --stat`, a few lines per file, and the commit message. Never paste full
  diffs into the conversation; the owner reviews them in the editor or on GitHub.
  Show a specific hunk only when asked. Agreeing with a point is not an OK.

## Code standards

- Python version from `.python-version` (3.12); dependencies locked in `uv.lock`.
- `make check` (`ruff check`, `ruff format --check`, `pytest`, `pip-audit`) passes before
  a pull request is opened. Upgrade a vulnerable package on its own branch.
- No secrets in the repo (`.env`, keys, keystores). Use `.env.example` for names only.
- Keep work reproducible: scripts and documented commands, never one-off manual steps.

## Repo-specific rules

- Python research repository; the template's Node and TypeScript standards are replaced
  by the Python ones above.
- The bootstrap commit was the only direct commit to `main`.
- Raw and processed data are never committed. `make fetch` records every download in
  `data/raw/MANIFEST.json`; `data/README.md` lists sources and terms.
- Every number in `paper/manuscript.md` comes from `results/numbers.json` via
  `scripts/05_render_paper.py`. Edit `paper/manuscript.template.md`, never the rendered file,
  and never type a result by hand.
- Analyses change through `config.yaml` (cohorts, gene sets, marker panels, seed), not by
  copying scripts. A new cohort is a config entry.
- New model code gets a test on simulated data with a known answer.
- Commit author: De Villiers Neethling <49192883+DevilEars@users.noreply.github.com>.
  Agents set it per clone (`git config user.name` / `user.email`) and never commit under
  their own name.
