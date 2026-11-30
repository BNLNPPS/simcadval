#!/usr/bin/env python3
# SPDX-License-Identifier: LGPL-3.0-or-later
"""Run the investigate-mismatch procedure with a model served by Ollama or an OpenAI-style API (stdlib only).

    ollama_agent.py --model MODEL --case out/eval/NAME [--answer shift10um] [--num-ctx 32768]
    ollama_agent.py --api openai --url https://HOST --model MODEL --case out/eval/NAME

--api openai posts to URL/v1/chat/completions (vLLM, LiteLLM, Ollama's /v1, ...). The API key is read
from the environment variable SIMCADVAL_API_KEY, else from --key-file; it is never logged.

The same procedure and tools as the Claude Code skill, so runs can be compared: system prompt =
the SKILL.md body, tools = `svtool.py spec --format openai`, every tool call runs
`scripts/svtool.py call NAME JSON`. Writes CASE/investigation/agent_<model>.jsonl and prints a JSON
summary; with --answer it also grades the diagnosis (scripts/grade.py). See docs/agent-eval.md.
"""
import argparse
import json
import os
import re
import subprocess
import sys
import time
import urllib.error
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SVTOOL = os.path.join(HERE, "svtool.py")
sys.path.insert(0, HERE)
from grade import ANSWERS, grade  # noqa: E402
PREFACE = """You are an investigation agent for the simcadval project. You act only by calling the provided \
tools (function calls); where the procedure below shows shell commands like `scripts/svtool.py TOOL --arg value`, \
call the tool TOOL with those arguments instead. Work on case {case}: pass "case": "{case}" to every tool. \
Finish by calling submit_diagnosis; if it returns ok:false, fix every error and call it again. When it returns \
ok:true, reply with the verdict in one sentence and stop.

"""


KEY_ENV = "SIMCADVAL_API_KEY"
KEY_FILE = "~/.config/simcadval/api_key"


def read_key(path):
    """The API key: $SIMCADVAL_API_KEY, else the first line of the key file; None if neither exists."""
    key = os.environ.get(KEY_ENV, "").strip()
    if key:
        return key
    path = os.path.expanduser(path)
    if not os.path.isfile(path):
        return None
    if os.stat(path).st_mode & 0o077:
        sys.exit(f"{path} is readable by others: run chmod 600 {path}")
    return open(path).readline().strip() or None


def post(url, body, key=None, timeout=1800):
    headers = {"Content-Type": "application/json"}
    if key:
        headers["Authorization"] = "Bearer " + key
    req = urllib.request.Request(url, data=json.dumps(body).encode(), headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return json.loads(r.read())
    except urllib.error.HTTPError as e:  # the body says what the server disliked
        raise RuntimeError(f"HTTP {e.code}: {e.read().decode(errors='replace')[:500]}") from None


def ask(a, msgs, tools, think, temperature, key):
    """One model turn. Returns (content, thinking, tool_calls, prompt_tokens, output_tokens)."""
    if a.api == "ollama":
        r = post(a.url + "/api/chat", {"model": a.model, "messages": msgs, "tools": tools, "stream": False,
                                       "think": think, "options": {"num_ctx": a.num_ctx, "temperature": temperature}})
        m = r.get("message", {})
        return (m.get("content") or "", m.get("thinking") or "", m.get("tool_calls") or [],
                r.get("prompt_eval_count", 0), r.get("eval_count", 0))
    body = {"model": a.model, "messages": msgs, "tools": tools, "stream": False, "temperature": temperature,
            "max_tokens": a.max_tokens}
    if think in ("low", "medium", "high"):  # sent only on request: some servers reject it for some models
        body["reasoning_effort"] = think
    r = post(a.url.rstrip("/") + "/v1/chat/completions", body, key)
    m = (r.get("choices") or [{}])[0].get("message") or {}
    u = r.get("usage") or {}
    return (m.get("content") or "", m.get("reasoning_content") or m.get("reasoning") or "",
            m.get("tool_calls") or [], u.get("prompt_tokens") or 0, u.get("completion_tokens") or 0)


def run_tool(name, args):
    try:
        p = subprocess.run([SVTOOL, "call", name, json.dumps(args)], capture_output=True, text=True,
                           timeout=3600, cwd=REPO)
        out = p.stdout.strip().splitlines()
        return out[-1] if out else json.dumps({"error": f"no output (rc {p.returncode}): {p.stderr[-300:]}"})
    except subprocess.TimeoutExpired:
        return json.dumps({"error": "tool timed out"})


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--model", required=True)
    ap.add_argument("--case", required=True)
    ap.add_argument("--api", choices=["ollama", "openai"], default="ollama",
                    help="ollama: URL/api/chat; openai: URL/v1/chat/completions")
    ap.add_argument("--url", help="server base URL (default for --api ollama: http://127.0.0.1:11434)")
    ap.add_argument("--key-file", default=KEY_FILE, help=f"API key file for --api openai, if ${KEY_ENV} is unset")
    ap.add_argument("--max-tokens", type=int, default=8192, help="output tokens per turn (--api openai)")
    ap.add_argument("--num-ctx", type=int, default=32768)
    ap.add_argument("--max-turns", type=int, default=60)
    # 7000 cut the last of 8 families in mismatch_families (7.5k chars) on the MiniSiD eval case
    ap.add_argument("--max-tool-chars", type=int, default=12000)
    ap.add_argument("--temperature", type=float, default=0.2)
    ap.add_argument("--think", default="true",
                    help="true/false or low/medium/high (gpt-oss); --api openai sends only low/medium/high")
    ap.add_argument("--wall-min", type=float, default=90)
    ap.add_argument("--skill", default=os.path.join(REPO, ".claude/skills/investigate-mismatch/SKILL.md"))
    ap.add_argument("--answer", choices=sorted(ANSWERS),
                    help="grade the diagnosis against this known answer (scripts/grade.py)")
    a = ap.parse_args()
    if a.url is None:
        if a.api == "openai":
            ap.error("--api openai needs --url")
        a.url = "http://127.0.0.1:11434"
    key = read_key(a.key_file) if a.api == "openai" else None
    skill = open(a.skill).read()
    skill = skill.split("---", 2)[2] if skill.startswith("---") else skill
    tools = json.loads(subprocess.check_output([SVTOOL, "spec", "--format", "openai"], cwd=REPO))
    msgs = [{"role": "system", "content": PREFACE.format(case=a.case) + skill},
            {"role": "user", "content": f"Investigate the mismatch in {a.case}."}]
    think = {"true": True, "false": False}.get(a.think, a.think)
    budget = int(a.num_ctx * 2.6)  # chars of history kept in full, roughly 0.8 of num_ctx in tokens
    inv = os.path.join(REPO, a.case, "investigation")
    os.makedirs(inv, exist_ok=True)
    log = open(os.path.join(inv, f"agent_{re.sub(r'[^A-Za-z0-9.]+', '_', a.model)}.jsonl"), "w")
    t0, ok, rescans, nudges, ncalls, errors = time.time(), False, 0, 0, 0, 0
    tok_in = tok_out = 0
    final = ""
    for turn in range(a.max_turns):
        if time.time() - t0 > 60 * a.wall_min:
            break
        # keep the context bounded: shorten the oldest tool results first
        total = sum(len(m.get("content") or "") for m in msgs)
        for m in msgs:
            if total <= budget:
                break
            if m["role"] == "tool" and len(m["content"]) > 400:
                total -= len(m["content"]) - 400
                m["content"] = m["content"][:400] + " ...[older output shortened; call the tool again if needed]"
        r = None
        for attempt in range(3):  # a server error (e.g. an unparsable tool call) is retried, warmer each time
            try:
                r = ask(a, msgs, tools, think, a.temperature + 0.4 * attempt, key)
                break
            except Exception as e:  # noqa: BLE001
                log.write(json.dumps({"turn": turn, "attempt": attempt, "error": str(e)}) + "\n")
                log.flush()
                time.sleep(5)
        if r is None:
            break
        content, thinking, calls, p_tok, o_tok = r
        tok_in += p_tok
        tok_out += o_tok
        msgs.append({"role": "assistant", "content": content, **({"tool_calls": calls} if calls else {})})
        rec = {"turn": turn, "t": round(time.time() - t0, 1), "prompt_tokens": p_tok,
               "out_tokens": o_tok, "content": content[:600], "thinking": thinking[:600], "calls": []}
        if not calls:
            log.write(json.dumps(rec) + "\n")
            log.flush()
            if ok:
                final = content
                break
            nudges += 1
            if nudges > 4:
                break
            msgs.append({"role": "user", "content": "Continue the procedure by calling tools. No diagnosis has been "
                                                    "accepted yet: finish with submit_diagnosis."})
            continue
        for tc in calls:
            fn = tc.get("function", {})
            name, args = fn.get("name"), fn.get("arguments", {})
            if isinstance(args, str):
                try:
                    args = json.loads(args)
                except ValueError:
                    args = {}
            if name == "rescan" and rescans >= 3:
                res = json.dumps({"error": "rescan budget (3) used up"})
            else:
                rescans += name == "rescan"
                res = run_tool(name, args)
            ncalls += 1
            try:
                rj = json.loads(res)
                errors += "error" in rj
                if name == "submit_diagnosis" and rj.get("ok"):
                    ok = True
            except ValueError:
                errors += 1
            if len(res) > a.max_tool_chars:
                res = res[:a.max_tool_chars] + " ...[truncated]"
            msgs.append({"role": "tool", "content": res, "tool_name": name} if a.api == "ollama" else
                        {"role": "tool", "content": res, "tool_call_id": tc.get("id", "")})
            rec["calls"].append({"name": name, "args": args, "result": res[:500]})
        log.write(json.dumps(rec) + "\n")
        log.flush()
    summary = {"model": a.model, "api": a.api, "case": a.case, "accepted": ok, "turns": turn + 1, "tool_calls": ncalls,
               "tool_errors": errors, "rescans": rescans, "nudges": nudges, "prompt_tokens": tok_in,
               "output_tokens": tok_out, "minutes": round((time.time() - t0) / 60, 1), "final": final[:300]}
    if a.answer:
        summary["grade"] = grade(os.path.join(REPO, a.case), a.answer)
    log.write(json.dumps({"summary": summary}) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
