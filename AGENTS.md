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

- Node version from `.nvmrc`; TypeScript in strict mode.
- `npm run typecheck` and `npm test` pass before a pull request is opened.
- `npm audit --audit-level=high` passes. Never run `npm audit fix --force`; upgrade
  the offending package on its own branch.
- No secrets in the repo (`.env`, keys, keystores). Use `.env.example` for names only.
- Keep work reproducible: scripts and documented commands, never one-off manual steps.

## Repo-specific rules

- This is a Python research repository. The Node and TypeScript code standards above
  are replaced by Python equivalents in the initial setup pull request; until then,
  only the commit, pull request, secrets and reproducibility rules apply.
- The bootstrap commit (this file, `CLAUDE.md`, `README.md`, `LICENSE`,
  `.claude/settings.json`, `.githooks/commit-msg`) was the only direct commit to `main`.
