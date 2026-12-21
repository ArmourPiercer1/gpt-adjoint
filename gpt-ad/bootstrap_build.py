#!/usr/bin/env python3
"""Recreate the ignored private GPT build tree from a licensed installation.

The repository does not contain GPT's proprietary libraries/executables.  This
script copies ``bin``, ``kernel`` and ``intel`` from a local GPT 3.55
installation into ``gpt-ad/build`` and installs the custom build scripts.  It
does not modify the installation.

Example (WSL):
    python3 gpt-ad/bootstrap_build.py \
        --gpt-root "/path/to/General Particle Tracer"
    bash gpt-ad/build.sh

On WSL, the standard Windows installation path is auto-detected when
``--gpt-root`` and ``GPT_ROOT`` are omitted.
"""
from __future__ import annotations

import argparse
import os
import shutil
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
SUPPORT = HERE / "build_support"


def default_gpt_root() -> Path | None:
    env = os.environ.get("GPT_ROOT")
    if env:
        return Path(env)
    candidates = [
        Path(r"C:\Program Files\General Particle Tracer"),
        Path("/mnt/c/Program Files/General Particle Tracer"),
    ]
    for candidate in candidates:
        if candidate.is_dir():
            return candidate
    return None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpt-root", default=None,
                    help="licensed GPT installation directory")
    ap.add_argument("--force", action="store_true",
                    help="replace an already existing private build tree")
    args = ap.parse_args(argv)
    root = Path(args.gpt_root) if args.gpt_root else default_gpt_root()
    if root is None or not root.is_dir():
        print("GPT installation not found; pass --gpt-root or set GPT_ROOT",
              file=sys.stderr)
        return 2
    required = [
        root / "kernel" / "gptelems.lib",
        root / "kernel" / "kernel.lib",
        root / "kernel" / "gdf.lib",
        root / "bin" / "makeelems.exe",
        root / "intel" / "libiomp5md.lib",
    ]
    missing = [str(p) for p in required if not p.is_file()]
    if missing:
        print("GPT installation is incomplete:\n  " + "\n  ".join(missing),
              file=sys.stderr)
        return 2

    build = HERE / "build"
    if build.exists():
        if not args.force:
            print(f"{build} already exists; use --force to recreate it",
                  file=sys.stderr)
            return 2
        shutil.rmtree(build)
    build.mkdir(parents=True)
    for name in ("bin", "kernel", "intel"):
        # The installed GPT tree is read-only.  copyfile (rather than copy2)
        # creates writable private copies, which makeelems/build need.
        shutil.copytree(root / name, build / name,
                        copy_function=shutil.copyfile)
    # Directory metadata is still copied from the read-only installation;
    # make the private tree writable so makeelems/build can replace files.
    for dirpath, _dirnames, filenames in os.walk(build):
        os.chmod(dirpath, 0o755)
        for name in filenames:
            os.chmod(os.path.join(dirpath, name), 0o644)
    for name in ("build_ad.bat", "run_makeelems.bat"):
        shutil.copy2(SUPPORT / name, build / name)
    shutil.copy2(SUPPORT / "elemlist", build / "kernel" / "elemlist")
    # The source and build.sh live one level above the build tree.
    print(f"created {build}")
    print("next: bash gpt-ad/build.sh   (WSL)  or run the two .bat files on Windows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
