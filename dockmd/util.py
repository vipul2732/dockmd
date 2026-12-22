"""Shared helpers: logging, shell, prompts, PBS submit/poll, JSON state."""

from __future__ import annotations

import json
import os
import re
import shlex
import subprocess
import sys
import time
from pathlib import Path

HOME = Path.home()


# --------------------------------------------------------------------------- #
# Console
# --------------------------------------------------------------------------- #
def say(msg: str = "") -> None:
    print(msg, flush=True)


def head(msg: str) -> None:
    bar = "=" * max(8, len(msg))
    print(f"\n{bar}\n{msg}\n{bar}", flush=True)


def warn(msg: str) -> None:
    print(f"[warn] {msg}", flush=True)


def die(msg: str) -> "NoReturn":  # type: ignore[name-defined]
    print(f"[error] {msg}", file=sys.stderr, flush=True)
    raise SystemExit(1)


# --------------------------------------------------------------------------- #
# Prompts (respect a global non-interactive mode)
# --------------------------------------------------------------------------- #
ASSUME_YES = False


def ask(prompt: str, default: str | None = None) -> str:
    if ASSUME_YES and default is not None:
        say(f"{prompt} [{default}]  -> {default}")
        return default
    suffix = f" [{default}]" if default is not None else ""
    while True:
        value = input(f"{prompt}{suffix}: ").strip()
        if value:
            return value
        if default is not None:
            return default


def ask_yesno(prompt: str, default: bool = True) -> bool:
    d = "Y/n" if default else "y/N"
    if ASSUME_YES:
        say(f"{prompt} [{d}]  -> {'yes' if default else 'no'}")
        return default
    while True:
        value = input(f"{prompt} [{d}]: ").strip().lower()
        if not value:
            return default
        if value in ("y", "yes"):
            return True
        if value in ("n", "no"):
            return False


def ask_path(prompt: str, must_exist: bool = True) -> Path:
    while True:
        raw = ask(prompt)
        p = Path(os.path.expanduser(raw)).resolve()
        if not must_exist or p.exists():
            return p
        warn(f"path not found: {p}")


def ask_float(prompt: str, default: float | None = None) -> float:
    while True:
        raw = ask(prompt, None if default is None else str(default))
        try:
            return float(raw)
        except ValueError:
            warn("enter a number")


# --------------------------------------------------------------------------- #
# Shell
# --------------------------------------------------------------------------- #
def run(cmd, cwd=None, env=None, check=True, capture=False, stdin_text=None,
        log=None):
    """Run a command. `cmd` may be a list or a shell string."""
    shell = isinstance(cmd, str)
    printable = cmd if shell else " ".join(shlex.quote(str(c)) for c in cmd)
    say(f"  $ {printable}")
    stdout = subprocess.PIPE if capture else None
    with _maybe_log(log) as logf:
        if logf is not None and not capture:
            stdout = logf
        proc = subprocess.run(
            cmd, cwd=cwd, env=env, shell=shell, check=False,
            input=stdin_text, text=True, stdout=stdout,
            stderr=subprocess.STDOUT if (capture or logf is not None) else None,
        )
    if check and proc.returncode != 0:
        die(f"command failed ({proc.returncode}): {printable}")
    return proc


class _maybe_log:
    def __init__(self, path):
        self.path = path
        self.f = None

    def __enter__(self):
        if self.path is not None:
            self.f = open(self.path, "a")
        return self.f

    def __exit__(self, *a):
        if self.f is not None:
            self.f.close()


def which(name: str) -> str | None:
    for d in os.environ.get("PATH", "").split(os.pathsep):
        p = Path(d) / name
        if p.is_file() and os.access(p, os.X_OK):
            return str(p)
    return None


# --------------------------------------------------------------------------- #
# PBS
# --------------------------------------------------------------------------- #
def have_pbs() -> bool:
    return which("qsub") is not None and which("qstat") is not None


def qsub(script: Path, variables: dict | None = None, name: str | None = None,
         out: Path | None = None) -> str:
    cmd = ["qsub"]
    if variables:
        kv = ",".join(f"{k}={v}" for k, v in variables.items())
        cmd += ["-v", kv]
    if name:
        cmd += ["-N", name]
    if out:
        cmd += ["-o", str(out)]
    cmd += [str(script)]
    proc = run(cmd, capture=True)
    job_id = proc.stdout.strip().splitlines()[-1].strip()
    say(f"  submitted {job_id}")
    return job_id


def qwait(job_id: str, poll_s: int = 30) -> None:
    """Block until a PBS job leaves the queue."""
    short = job_id.split(".")[0]
    say(f"  waiting for {short} (polling every {poll_s}s; safe to Ctrl-C and resume)")
    while True:
        proc = subprocess.run(["qstat", job_id], capture_output=True, text=True)
        if proc.returncode != 0:
            # job no longer known to the scheduler => finished
            return
        state = _qstat_state(proc.stdout, short)
        if state in ("C", None):
            return
        time.sleep(poll_s)


def _qstat_state(text: str, short: str) -> str | None:
    for line in text.splitlines():
        if line.startswith(short):
            cols = line.split()
            if len(cols) >= 5:
                return cols[4]
    return None


# --------------------------------------------------------------------------- #
# State (resume support)
# --------------------------------------------------------------------------- #
def load_state(workdir: Path) -> dict:
    p = workdir / "state.json"
    if p.exists():
        return json.loads(p.read_text())
    return {}


def save_state(workdir: Path, state: dict) -> None:
    (workdir / "state.json").write_text(json.dumps(state, indent=2) + "\n")


def conda_python(env: str) -> str:
    return str(HOME / ".conda" / "envs" / env / "bin" / "python")
