#!/usr/bin/env bash
# Rebuild gpt_ad.exe from the private GPT build tree.
# Run from WSL on the Windows host that has GPT + Visual Studio installed.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
build="$here/build"
if [[ ! -f "$build/kernel/gptelems.lib" || ! -f "$build/kernel/elemlist" \
      || ! -f "$build/run_makeelems.bat" || ! -f "$build/build_ad.bat" ]]; then
  echo "missing build tree under $build" >&2
  echo "run: python3 gpt-ad/bootstrap_build.py --gpt-root <GPT installation>" >&2
  exit 1
fi
if ! command -v wslpath >/dev/null || ! command -v cmd.exe >/dev/null; then
  echo "this rebuild script is for WSL; run build\\run_makeelems.bat and build\\build_ad.bat directly on Windows" >&2
  exit 1
fi
win_build="$(wslpath -w "$build")"
if cmd.exe /c "echo ok" >/dev/null 2>&1; then
  win_cmd=(cmd.exe)
elif [[ -x /init ]]; then
  # Restricted WSL sandboxes may expose the interop helper without a PE
  # binfmt entry for cmd.exe.
  win_cmd=(/init "$(command -v cmd.exe)")
else
  echo "cannot launch Windows cmd.exe from this WSL environment" >&2
  exit 1
fi
"${win_cmd[@]}" /c "pushd $win_build & call run_makeelems.bat"
"${win_cmd[@]}" /c "pushd $win_build & call build_ad.bat"
echo "built $build/bin/gpt_ad.exe"
