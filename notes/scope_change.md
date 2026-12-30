# Changelog: change of scope

## 29 December 2026: local simulation only

**What changed**

- AQORA, the Quantinuum H2 emulator and qBraid are no longer used. The supervisor said on 27 December that the emulator is not needed. Every experiment runs locally.
- Milestone M4 is now "d* model: derivation and tests". It replaces the emulator campaign.
- The main model uses a two-qubit error that depends on the gate angle: eps_k = eps (b + a 2^-k), a = 2(1 - b), b = 0.241, eps = p2 = 1.28e-3. These numbers come from the H2 emulator data sheet and have been checked against it (`notes/platform.md`). b = 1 is the earlier uniform model.

**M4 tasks**

| Task | Content | State |
|---|---|---|
| 4.1 | Uniform model (b = 1), checked on Task A | done |
| 4.2 | Out-of-sample consistency check on Tasks B and C (predictions written after the data existed; not blind) | done |
| 4.3 | Angle-dependent model and noise | done |
| 4.4 | Slope and threshold tests for b = 1, 0.241, 0.05, 0 | done; b = 0 inconclusive |
| 4.5 | Blind test on Tasks B and C (predictions committed 29 Dec 00:55, results 10:02) | done, all criteria passed |
| 4.6 | Novelty check (`notes/novelty_check.md`) and report section (`report/dstar_model.tex`) | section, related-work table and parameter check done; one paper still to read |

**In the repository**

- The Guppy, AQORA and qBraid code, its tests, job lists and settings are in `legacy/`, marked as not used in the final study. The `aqora` section of `config/experiment.yaml` and 42 packages that only this code needs were removed from the main setup. The main code does not import it (`tests/test_local_only.py`), and its tests are skipped when its packages are missing.
- `scripts/setup.sh` no longer creates `.env`, because no key is needed.
- The 4-qubit test on a free qBraid simulator, mentioned in the tracker (task 1.3), was not an H2 run and is not used. Its output is not in this repository.

**Wording:** our data are "H2-like local simulation", never emulator or hardware results.
