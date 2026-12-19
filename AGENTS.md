# 数学专攻 workspace instructions

- Current task: solve pure mathematics Problem M in `MATH-PROBLEM.md` using only linear algebra, spectral theory, convex geometry, real algebraic geometry, and linear matrix inequalities.
- Read `MATH-PROBLEM.md`, `README.md`, and this file before acting. Do not invoke external memory or old conversations; use only this repository and your own derivations.
- New work goes under `BREAKTHROUGH/PROBLEM/`. Do not overwrite `MATH-PROBLEM.md`, `README.md`, `AGENTS.md`, or other baseline files.
- Only access this repository. Do not access, read, clone, or cite any other repository (local or remote), its branches, commits, issues, or files. Mathematical literature search is allowed, but never enter another repository.

## Mandatory auto-sync

Work on `main`. A checkpoint is any verified lemma, theorem, explicit LMI description, counterexample, lower bound, proof-step validation, or rigorously excluded attack route — not completion of all four subproblems. At every checkpoint:

1. `git pull --rebase origin main` (or fetch and rebase).
2. Verify what changed with `git status` and `git diff`.
3. `git add -A` and commit with a descriptive message.
4. `git push origin main`; the local `post-commit` hook also attempts this automatically.
5. Verify `git ls-remote origin refs/heads/main` equals `git rev-parse HEAD`. If not, fix the push before continuing.

Never force-push, rewrite history, or commit secrets/tokens. If a push fails, record it and retry; do not treat local commits as synced.

## Agent Teams / collaboration mode

- If Agent Teams or collaboration mode is enabled, the **main agent is the only Git committer and pusher**.
- Subagents must not run `git commit`, `git push`, or modify shared branches; they write only in disjoint assigned directories under `BREAKTHROUGH/PROBLEM/` and return reports with file paths.
- The main agent reviews, integrates, commits, and pushes; verify the remote SHA after integration.
- Use at most a few genuinely independent lines: for example a `K_J` line, a `K_M` line, and an independent verification/counterexample line. Do not duplicate the same search.
- Multi-agent votes, parallel reports, and task completion are not proofs. The main agent must verify every claim independently.

## Pure mathematics rules

- Problem M is about explicit LMI descriptions, spectrahedrality, and minimal description size. It is a pure mathematics problem.
- A proof must be rigorous. Finite numerical checks may illustrate but do not prove a general statement.
- Do not stop at a literature review, a definition, a finite experiment, one checkpoint, or a statement of difficulty. Produce a theorem, counterexample, or complete obstruction.
- Report after each checkpoint, including the commit hash, but continue automatically. Do not ask for confirmation to continue.
