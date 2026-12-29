# Working rules

## First time on a computer

1. Run `bash scripts/setup.sh`.
2. Set your git identity for this repository. Use an email that is added to your GitHub account, otherwise your commits are not linked to you:

   ```bash
   git config user.name "Your Name"
   git config user.email "you@example.com"
   ```

The study runs locally, so no platform account or key is needed.

## Branches

- Ravindu works on `Ravindu` and Himaya on `Himaya`. Nobody commits directly to `main`.
- Finished work goes to `main` through a pull request, and the other person reviews it. GitHub runs every test on the pull request: merge only when they pass.
- Before starting a task, bring in the latest `main`:

  ```bash
  git fetch origin
  git merge origin/main
  ```

## Commits

- One tracker task per commit where possible, with its ID: `feat(metrics): add bootstrap CI (task 2.6)`.
- Types: `feat`, `fix`, `test`, `docs`, `chore`, `data`.
- Run `pytest` first. Do not commit failing tests.
- Commits are authored by the person who made them. No AI co-author or attribution lines.

## Environment

- Python 3.12 and the exact versions in `requirements.txt`, on both computers. `pytest` fails if they differ.
- To add a package, install it, run `pip freeze > requirements.txt`, commit that file and tell the other person.
- After pulling a change to `requirements.txt`, run `bash scripts/setup.sh` again.

## Keys

- This repository is public. Keys belong only in `.env`, which git ignores. If a key is ever committed, replace it at once: deleting it later is not enough.
- Do not submit jobs to any outside platform. The emulator route was dropped: see `notes/scope_change.md`.

## Results and shared files

- Each results file has one owner, the owner of its tracker task. Only that person appends to it, so branches do not conflict.
- Never edit results by hand, and never change a results file that is already committed. New runs go to new files.
- Write and commit a predictions file before the runs that test it, and never change it afterwards.
- Call our data "H2-like local simulation", never emulator or hardware results.
- Commit code before a run that counts. `git_commit` then records the exact version, without `-dirty`.
- Agree before changing `config/experiment.yaml` or the columns in `src/results_schema.py`.
- The tracker is a binary file that git cannot merge, so only one person edits it at a time.
