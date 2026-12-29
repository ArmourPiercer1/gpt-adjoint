"""Run the custom GPT executable from WSL or native Windows."""
from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
import errno
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping, Sequence


@dataclass
class RunResult:
    returncode: int
    stdout: str
    stderr: str
    output: Path


def default_exe() -> Path:
    env = os.environ.get("GPT_AD_EXE")
    if env:
        return Path(env)
    # .../AD/python/gpt_ad/runner.py -> .../AD/gpt-ad/build/bin/gpt_ad.exe
    return Path(__file__).resolve().parents[2] / "gpt-ad" / "build" / "bin" / "gpt_ad.exe"


def _is_wsl() -> bool:
    return os.name != "nt" and shutil.which("cmd.exe") is not None


def _win_path(path: Path) -> str:
    p = subprocess.run(["wslpath", "-w", str(path)], check=True,
                       capture_output=True, text=True)
    return p.stdout.strip()


def _wsl_env_names() -> set[str]:
    """Names already listed in WSLENV (the interop forwarding list)."""
    names = set()
    for part in os.environ.get("WSLENV", "").split(":"):
        if not part:
            continue
        names.add(part.split("/", 1)[0])
    return names


def _quote_windows(arg: str) -> str:
    # Simple quoting sufficient for GPT's CLI (paths and var=value tokens).
    if not arg or any(c.isspace() or c in '&|<>^"' for c in arg):
        return '"' + arg.replace('"', '\\"') + '"'
    return arg


def run_gpt_ad(
    deck: str | Path,
    cwd: str | Path,
    *,
    output: str = "ad_out.gdf",
    exe: str | Path | None = None,
    extra_args: Sequence[str] = (),
    threads: int = 0,
    timeout: float | None = None,
    gdf: bool = True,
    env: Mapping[str, str] | None = None,
) -> RunResult:
    """Run ``gpt_ad.exe -o output deck [extra_args]`` in *cwd*.

    On WSL the executable lives on the Linux filesystem.  A tiny .bat file is
    created in *cwd* so that Windows gets a valid working directory (UNC
    current directories are not supported by cmd.exe).

    *env* adds environment overrides for the child process (for example the
    ``GPT_AD_GAUGE_*`` quadrature settings provided by ``Config.gauge_env``).
    """
    cwd = Path(cwd).resolve()
    child_env = None
    if env:
        child_env = {**os.environ, **{str(k): str(v) for k, v in env.items()}}
        if os.name != "nt":
            # WSL interop only forwards the variables listed in WSLENV to the
            # Windows side; without this the child silently keeps the Windows
            # environment and every override is lost.
            forwarded = [k for k in env if str(k) not in _wsl_env_names()]
            if forwarded:
                parts = [p for p in os.environ.get("WSLENV", "").split(":")
                         if p]
                parts.extend(forwarded)
                child_env["WSLENV"] = ":".join(parts)
    deck = Path(deck)
    if not deck.is_absolute():
        deck = cwd / deck
    exe = Path(exe) if exe is not None else default_exe()
    if not exe.is_file():
        raise FileNotFoundError(
            f"gpt_ad executable not found: {exe}. Build it first or set GPT_AD_EXE.")
    out_path = cwd / output
    cli = []
    if gdf:
        cli += ["-o", output]
    if threads and int(threads) > 0:
        cli += ["-j", str(int(threads))]
    cli.append(deck.name)
    cli += [str(a) for a in extra_args]

    if os.name == "nt":
        cmd = [str(exe)] + cli
        proc = subprocess.run(cmd, cwd=str(cwd), capture_output=True,
                              text=True, errors="replace", timeout=timeout,
                              env=child_env)
        return RunResult(proc.returncode, proc.stdout, proc.stderr, out_path)

    if not _is_wsl():
        raise RuntimeError("cannot execute a Windows GPT binary outside WSL/Windows")

    exe_win = _win_path(exe)
    cli_win = " ".join(_quote_windows(a) for a in cli)
    bat = cwd / f"_gpt_ad_run_{os.getpid()}.bat"
    bat.write_text(
        "@echo off\n"
        'pushd "%~dp0"\n'
        f'"{exe_win}" {cli_win}\n'
        "exit /b %ERRORLEVEL%\n",
        encoding="utf-8",
    )
    try:
        bat_win = _win_path(bat)
        cmd = ["cmd.exe", "/c", bat_win]
        try:
            proc = subprocess.run(cmd, cwd=str(cwd),
                                  capture_output=True, timeout=timeout,
                                  env=child_env)
        except OSError as exc:
            # Some restricted WSL sandboxes expose the WSL init helper but do
            # not register the PE binfmt entry.  The helper is the same
            # interpreter WSL uses for Windows interop; only use it when the
            # normal cmd.exe launch is unavailable.
            if exc.errno != errno.ENOEXEC or not Path("/init").is_file():
                raise
            cmd_exe = shutil.which("cmd.exe")
            if not cmd_exe:
                raise
            proc = subprocess.run(["/init", cmd_exe, *cmd[1:]], cwd=str(cwd),
                                  capture_output=True, timeout=timeout,
                                  env=child_env)
        stdout = proc.stdout.decode("utf-8", errors="replace")
        stderr = proc.stderr.decode("utf-8", errors="replace")
        return RunResult(proc.returncode, stdout, stderr, out_path)
    finally:
        try:
            bat.unlink()
        except OSError:
            pass
