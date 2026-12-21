# Licensing and open-source release boundary

This is engineering guidance, not legal advice.  Confirm the terms of your
GPT license with your institution and, if necessary, Pulsar Physics before a
public release.

## What is verifiable from this workspace

* **GPT is a commercial product of Pulsar Physics.**  The installed GPT 3.55
  tree contains an `elems/sources/` implementation and a programmatic Custom
  Elements interface.  The installed `readme.txt` documents the interface and
  third-party OpenCascade terms; no separate GPT EULA text was present in the
  installed tree inspected for this repository.
* Pulsar Physics' public GPT page describes GPT as a commercial package and
  says the source code of built-in elements is available so users can develop
  custom models for specific beamline components.  Its Community page also
  distributes source contributions for custom elements (for example IONATOR
  and Pulsar-authored custom elements).  See
  [Pulsar Physics GPT](https://www.pulsar.nl/gpt/index.html) and
  [GPT Community](https://www.pulsar.nl/gpt/community.html).
* This repository does **not** contain GPT binaries, kernel libraries,
  proprietary headers, installed element-source trees, manuals, license keys,
  or generated GPT executables.  `gpt-ad/build/` is deliberately ignored and
  is reconstructed from a licensed installation by
  `gpt-ad/bootstrap_build.py`.

## What this means for a source release

Subject to the applicable GPT EULA, the natural open-source boundary is a
**source-only, bring-your-own-licensed-GPT** release:

1. **Our original code and documentation** — the Python package, tests,
   examples, docs, and the C++ custom-element sources in `gpt-ad/src/` — are
   offered under the repository's `LICENSE` (Apache-2.0).
2. **Do not redistribute GPT components.**  That includes `gpt-ad/build/**`,
   any rebuilt `gpt_ad.exe`, `gpt.exe`, `kernel/*.lib`, `gptelems.lib`, GPT
   headers, `elems/sources/`, the PDFs/CHM manuals, or a license key/ProductID.
   A linked `gpt_ad.exe` contains GPT kernel code and is not covered by this
   project's license.
3. **Users must supply their own GPT installation.**  They build the private
   `gpt-ad/build/` copy locally and comply with their own Pulsar license.
4. **C++ custom elements need a license check.**  Our `ad_*.cpp` sources
   include the GPT SDK header `elem.h` and implement custom elements against
   the documented kernel interface.  Pulsar's custom-element mechanism and
   community sharing indicate that user custom-element source is intended to
   be shareable, but no formal license text was available to verify the exact
   redistribution scope.  Before a public release, review your GPT EULA or
   obtain written confirmation from Pulsar Physics that publishing these
   custom-element sources is permitted.  If that check fails, the fallback is
   to release only the independent Python layer and keep the C++ extension
   source private (or request permission).
5. **Exclude exploratory extracted material.**  `custom-elements-probe/`
   contains source/manual-derived probe notes and is marked `export-ignore` in
   `.gitattributes`; it should not be part of a public code release.  The
   downloaded paper corpus/full text is ignored and must not be redistributed.
6. **No endorsement.**  State clearly that GPT-AD is independent and not
   affiliated with or endorsed by Pulsar Physics; `NOTICE` contains this
   notice.

## Practical answer

* **Can the AD module be open-sourced?**  **Yes for our original source in a
  source-only distribution**, provided the GPT EULA review above confirms the
  custom-element-source point and no GPT files/binaries are bundled.
* **Can a prebuilt `gpt_ad.exe` or a copy of GPT be open-sourced?**  **No**
  without explicit written permission from Pulsar Physics; those artifacts
  contain proprietary GPT code.
* Until the EULA confirmation is recorded, keep a public release behind the
  release checklist in [release.md](release.md).
