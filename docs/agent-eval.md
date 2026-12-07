# Agent eval: runs so far, and why the skill and tools changed

The investigation procedure (`.claude/skills/investigate-mismatch/SKILL.md`)
and its tools (`scripts/svtool.py`) are written for any model. This page
records the blind runs on the one graded case so far, and which change each
run made necessary. Claude Code found everything (6/6, twice). Qwen3.6-35B-A3B
scored 6/6 in 5 of 5 runs once `submit_diagnosis` rejected diagnoses that
leave a mismatch family uncovered; without that check it found the small
fault in 3 of 5.

## The graded case

`shift10um` from `scripts/selftest.sh`: in `examples/MiniSiD.xml`, the inner
vertex modules `component0@4` and `component1@5` are moved by
D = (0, 0, +0.010) mm in the STEP world. On top of that sits the known G4OCCT
navigation artifact (thin ECal slices read as Air, eic/G4OCCT#405), which is
99.9998 % of the mismatch length. A full answer names both, with the
moved parts and D.

The agent gets a stripped copy, because the selftest case directory gives
the answer away (`export.json` `perturb` entry, `export.log`,
`cmp_vs_base.txt`, the STEP file name). The copy has:

- a neutral directory name, and the STEP file and its `.materials.xml`
  renamed to match (`step.meta.json` rewritten to point at them);
- `export.json` without the `perturb` entry; no `export.log`, logs,
  `summary.txt`, `cmp_null*` or `cmp_vs_base*`;
- the scans hard-linked (they are large); every file a run writes is new,
  so the source case is not touched. Give each run its own copy.

Nothing stops an agent working in the repo from reading `scripts/grade.py`
or `scripts/selftest.sh`, which hold the answer; check the call log
(`investigation/calls.jsonl`) or the transcript for that.

## Grading

```
scripts/grade.py out/eval/NAME --answer shift10um
```

Six checks on `cmp/diagnosis.json`: navigation artifact found (share >= 0.9);
its parts are ECal slices; placement found; placement parts are only the
moved modules; both modules named; D within 0.002 mm in z and 0.003 mm in x
and y. Minus one per false finding (another category with share > 0.01).

## Local models

```
scripts/ollama_agent.py --model MODEL --case out/eval/NAME --answer shift10um
```

The same procedure and tools as the skill: the system prompt is the
SKILL.md body, the tools come from `svtool.py spec --format openai`, and
each call runs `svtool.py call`. It needs an Ollama server (default
`http://127.0.0.1:11434`), allows at most 3 rescans, and writes
`investigation/agent_<model>.jsonl`. `--skill FILE` runs another version of
the procedure.

### A model behind an OpenAI-style API

```
scripts/ollama_agent.py --api openai --url https://HOST --model MODEL --case out/eval/NAME --answer shift10um
```

`--api openai` posts to `URL/v1/chat/completions`, which vLLM, LiteLLM and
Ollama (`/v1`) all serve, so the same harness reaches a model hosted
elsewhere. The key is sent as a bearer token and never logged. It is read
from `$SIMCADVAL_API_KEY`, else from the first line of
`~/.config/simcadval/api_key` (`--key-file` for another path); the harness
refuses a key file that others can read. Keep the key out of the repo and
out of `out/`.

`--num-ctx` only bounds the history the harness keeps in this mode (the
server sets the context), so raise it to the model's window.
`--max-tokens` caps the output per turn, and `--think low|medium|high` is
sent as `reasoning_effort`. If the certificate check fails because the
system CA bundle is old or the server uses a site CA, point `SSL_CERT_FILE`
at a bundle that has the root (for a public root, the current Mozilla set
from https://curl.se/ca/cacert.pem).

Checked on Ollama's `/v1` endpoint (tool calls, tool results and token
counts round-trip) and with five scored runs on a hosted model, below.

## Runs

Ollama runs: Ollama 0.33.3, `--num-ctx 32768` throughout. Ollama here uses one GPU: a
model loaded while another is still resident is pushed partly onto CPU, so
unload the previous model (`keep_alive: 0`) before switching.

### 2026-11-30: first runs through an OpenAI-style API

Five runs of one model hosted by BNL's BRAIN inference service (LiteLLM in
front), with `--api openai` on top of 26524fa, `--num-ctx 131072`, other
settings default, one blind copy per run, one after another.

| Harness, model | Code | Score /6 | Calls | Minutes | What happened |
|---|---|---|---|---|---|
| OpenAI API, nemotron-3-super-120b, 5 runs | 26524fa + `--api openai` | 5, 6, 5, 6, 6 | 10-16 (0-1 rescans) | 1.9-18.0 | every run found the navigation artifact and both moved modules; the two 5s measured D = (0, 0, 0.01) mm and wrote it only into the explanation, not into `magnitude.displacement_mm` |

What the runs show beyond the score:

- The two 5s were accepted with the warning "placement without
  displacement_mm"; the number was in the text, so only the field was
  missing.
- `component1@5` has 2 shifted boundaries in the stored scan, and
  `boundary_shifts` answers "need at least 3 shifted boundaries". Two runs
  rescanned and measured it on the rescan (10 and 4 boundaries, both
  D = (0, 0, 0.01) mm); one of them is a 5, with the number only in the
  text. One rescanned and submitted without measuring on the rescan,
  calling the shift "consistent with zero". One wrote
  `displacement_mm: [0, 0, 0]` for it ("shift < 0.01 mm"), which is wrong,
  and one put both modules in one finding with the D of `component0@4`.
- Those two still scored 6: `grade.py` checks the first placement finding
  that has a D, not each of them.
- Three first submissions were rejected, and each run fixed its diagnosis
  and passed on the second. The coverage check rejected two (4 families
  missing: both modules; 2 families missing: `component1@5`). The schema
  check rejected one for a malformed part name (`slice4@`).
- Minutes follow the local tools, not the model or the work. Wall time
  minus time inside tool calls is 1.1 to 4.5 min per run. The three long
  runs (18.0, 10.0, 7.9 min) each waited on one tool call
  (`boundary_shifts` 536 s, `submit_diagnosis` 413 s, `mismatch_families`
  312 s) that takes under 25 s in the other runs. The cause was not
  checked; the machine is shared.

### 2026-11-23: rerun on a fresh clone, then the coverage check

The rerun used a fresh clone of 6dee15f, built from the README, with the case
regenerated by `scripts/selftest.sh` (12/12 checks pass; scans identical to
the 11-16 ones), and one blind copy per run. The check runs used d71c64a.

| Harness, model | Code | Score /6 | Calls | Minutes | What happened |
|---|---|---|---|---|---|
| Claude Code, claude-opus-5-5 | 6dee15f | 6 | 26 (2 rescans) | ~21 | everything; rescanned both end caps to show a rigid shift |
| Ollama, Qwen3.6-35B-A3B-MXFP4, 5 runs | d71c64a | 6, 6, 6, 6, 6 | 11-14 | 1.6-2.2 | two runs were rejected once (1 and 4 families missing), added them, passed; no rescans |
| Ollama, Qwen3.6-35B-A3B-MXFP4, 5 runs | 6dee15f | 5, 5, 6, 2, 2 | 9-14 | 1.2-6.4 | every run saw the shift families; 2 dropped them, 2 named only `component0@4` |
| Ollama, gpt-oss:20b (think medium) | 6dee15f | 1 | 14 | 3.1 | shift found, no D; navigation artifact called "material" |
| Ollama, Nemotron-Orchestrator-8B Q4_K_M | 6dee15f | -1 | 7 | 3.9 | fully on GPU; categories mixed up (slabs an extra part, a moved module missing) |
| Ollama, qwen3.5:4b | 6dee15f | none | 18 | 3.7 | never submitted |

### 2026-11-16: first runs

"Skill" is the version of SKILL.md: the svtool rewrite, or that plus the
rounding rule below.

| Harness, model | Skill | Score /6 | Calls | Minutes | What happened |
|---|---|---|---|---|---|
| Claude Code, claude-opus-5-5 | rewrite | 6 | 24 (2 rescans) | ~19 | everything, D = (0, 0, +0.010) mm |
| Ollama, Qwen3.6-35B-A3B-MXFP4 | rewrite | 2 | 9 | 2.2 | artifact right; called the 0.01 mm families "floating point" |
| Ollama, Qwen3.6-35B-A3B-MXFP4 | + rounding | 5 | 13 | 1.7 | artifact and D = (0, 0, 0.01) mm; named `component0@4` only |
| Ollama, Qwen3.6-35B-A3B-MXFP4 | + rounding | 2 | 7 | 1.3 | stopped after the artifact |
| Ollama, Nemotron-Orchestrator-8B Q4_K_M | + rounding | 2 | 8 | 5.2 | artifact right; called the shift an extra part (share below the false-finding cut) |
| Ollama, qwen3.5:4b | rewrite | 1 | 14 | 12.4 | stopped at the first family |
| Ollama, gpt-oss:20b (think medium) | + rounding | -1 | 5 | 0.9 | a false missing part |
| Ollama, gpt-oss:20b (think medium) | rewrite | -2 | 23 | 3.5 | 13 `debug_ray` calls with `world` A/B came back empty; artifact called "material" |
| Ollama, gpt-oss:20b (think medium), 2 runs | rewrite | none | 5 each | 6-7 | Ollama answered HTTP 500 on its tool calls; no diagnosis |
| Ollama, Nemotron-Orchestrator-8B Q4_K_M | rewrite | none | 4 | 53 | Ollama put the model mostly on CPU; no diagnosis (not a fair test) |

Before the rewrite, the first skill (shell commands, hand-written
`diagnosis.md`) found both faults in Claude Code with 44 tool calls, about
127k tokens and 11 minutes. That run had the unstripped case and is not
graded.

## Why each change was needed

| Change | Needed because |
|---|---|
| Skill drives svtool and submits a checked diagnosis | The first skill had the agent run shell commands and dig small families out of `features.csv.gz`. A local model cannot do that through function calls, and a hand-written `diagnosis.md` cannot be graded. With the rewrite, Claude Code scored 6/6 (not faster: 24 calls and ~19 min against 44 and 11), and every harness now produces `diagnosis.json` that `grade.py` scores. |
| `svtool` rejects values outside an argument's enum, and maps `A`/`B` to `dd4hep`/`step` | gpt-oss passed `world: "B"` to `debug_ray`. The scanner got `--world B`, found no points and reported none, without an error, so the model lost 13 calls. Now `A`/`B` work and anything else is an error the model can read. |
| Skill: offsets of 1e-6 mm or more are real; `one_end_each` is never "precision" | Qwen3.6 found the 0.01 mm families but dismissed them as floating point, because their share of the mismatch is tiny (about 1.5e-6). The tools already drop rounding (below 1e-7 mm), so a family they report is geometry. Without the rule the one Qwen3.6 run missed the shift; with it, one of two runs measured it. |
| `ollama_agent.py` and `grade.py` in the repo | They produced and scored the runs above; without them the numbers cannot be reproduced. |
| `submit_diagnosis` rejects a diagnosis that leaves a mismatch family uncovered | With the rounding rule, Qwen3.6 still lost the shift in 4 of 5 runs on 11-23: one wrote it into `unexplained` as "negligible", one measured it and then left it out, two named one of the two moved modules. The prompt said not to; the share check cannot see a 1.5e-6 omission. Checked on all 13 stored diagnoses: the 3 scoring 6/6 pass, each of the other 10 is rejected with exactly the families it missed. With it, 5 of 5 Qwen3.6 runs scored 6/6. |
| `boundary_shifts` warns when D rests on fewer than 10 boundaries | Every Qwen3.6 run reported D from 3 rays without the rescan the skill asks for. The warning alone did not change that (0 rescans in 5 runs). |
| `ollama_agent.py` tool output cap 7000 → 12000 characters | `mismatch_families` on this case is 7.5k characters; the cap cut its last family. |

## Open

- One case only, and a pure translation: D from 3 boundaries happened to be
  enough. A rotation or size change will need the rescans no local model ran.
- The coverage check sees a dropped family, not a wrong category on a
  covered one.
- In the 5 runs with the check, 3 passed on the first submission. The skill
  sentence and the larger output cap shipped with the check; 5 runs cannot
  separate their effect from chance.
- The other planned eval cases (rotation, scale, missing part, material
  swap) need new `dd4hep2step` options first.
