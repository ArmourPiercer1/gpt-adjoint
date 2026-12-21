# Source-release checklist

Run this before creating a public tag or source archive.  The technical
release is source-only; see [licensing.md](licensing.md) for the legal
boundary.

## License and scope

- [ ] Read your GPT EULA (or obtain written confirmation from Pulsar Physics)
      for publication of custom-element source that includes `elem.h` and
      links GPT at build time.
- [ ] Keep `LICENSE` (Apache-2.0) and `NOTICE` at the repository root.
- [ ] State in the release notes that GPT is not included, is commercial, and
      must be installed separately under the user's own license.
- [ ] Confirm `custom-elements-probe/` is exported out of source archives via
      `.gitattributes` and not linked from public docs.
- [ ] Do not upload GPT manuals, extracted manual text, installed element
      sources, `gpt-ad/build/**`, `gpt_ad.exe`, `gpt.exe`, libraries, or
      license keys.  `tests/_work*/`, `.uv-cache/`, and `paper.fulltext.txt`
      must remain ignored.

## Package checks

```bash
python3 -m compileall -q python tests
python3 -m gpt_ad --version
PYTHONPATH=$PWD/python python3 tests/run_validation.py   # requires built gpt_ad.exe
# optional: test extra and heavy validation
# pip install ".[test]"
# PYTHONPATH=$PWD/python python3 tests/run_rf_validation.py
# PYTHONPATH=$PWD/python python3 tests/run_reverse_validation.py
# PYTHONPATH=$PWD/python python3 tests/run_reverse_tree_study.py --only baseline
```

- [ ] `python3 -m pip wheel .` / `python3 -m pip install --no-deps .` work
      from a clean checkout and the wheel contains only the `gpt_ad` Python
      package (no GPT binaries or `.exe`/`.lib`).
- [ ] From a clean source export, `gpt-ad --help` works; `gpt-ad gradient`
      fails with a clear message telling the user to build GPT-AD / set
      `GPT_AD_EXE` when no executable is present.
- [ ] `git ls-files` contains no GPT binaries, object files, libraries,
      manuals, cached papers, or local absolute paths in public docs/skills.
- [ ] The expected `git archive` has no `custom-elements-probe/` entries.
- [ ] Tag the release only after the license check and package checks are
      recorded.

## Version

Current package version: `0.4.0` (see `pyproject.toml`).  Bump the version in
`pyproject.toml` and `python/gpt_ad/__init__.py` together; add a changelog
entry for public releases.
