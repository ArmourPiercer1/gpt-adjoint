# Installation and build

`gpt-ad` is distributed as **source for our original Python/C++ extension**.
It does not bundle General Particle Tracer (GPT).  You need your own licensed
GPT 3.55 installation and a Windows C++ build environment (or WSL on a Windows
host with Visual Studio and GPT installed on Windows).

## 1. Install the Python package

The Python package has no mandatory runtime dependencies.  From the repository
root:

```bash
python3 -m pip install .
# or editable for development
python3 -m pip install -e .
```

The `test` extra adds the optional packages used by the validation and study
scripts:

```bash
python3 -m pip install ".[test]"
```

Verify the installed command:

```bash
gpt-ad --version
```

`gpt-ad` needs an AD-enabled GPT executable.  By default it looks for the
repository build at `gpt-ad/build/bin/gpt_ad.exe`; an installed wheel has no
such file, so set `GPT_AD_EXE` or pass `--exe`:

```bash
export GPT_AD_EXE=/path/to/gpt-ad/build/bin/gpt_ad.exe
```

## 2. Build the AD-enabled GPT executable

The custom elements are statically linked into a rebuilt copy of GPT.  The
repository deliberately does not commit `gpt-ad/build/` because it contains
GPT's proprietary binaries and libraries.

From a licensed GPT installation:

```bash
python3 gpt-ad/bootstrap_build.py \
    --gpt-root "/path/to/General Particle Tracer"
bash gpt-ad/build.sh
```

On Windows, pass the installation directory to `bootstrap_build.py`, then run
`build\run_makeelems.bat` and `build\build_ad.bat` under the build tree.  The
sample path for a standard Windows installation is:

```
C:\Program Files\General Particle Tracer
```

`README.md` and `docs/status.md` contain the tested toolchain details.  The
original GPT installation is never modified; the build happens in the private
`gpt-ad/build/` copy.

## 3. Verify the build

From the repository root:

```bash
python3 -m gpt_ad check examples/quadrupole.in work_quad --tol 1e-5
python3 -m gpt_ad gradient examples/quadrupole.in work_quad \
    --metric mean_x --selectors quad1.G --tol 1e-5
```

For the full end-to-end validation:

```bash
PYTHONPATH=$PWD/python python3 tests/run_validation.py
```

The validation suite requires the built `gpt_ad.exe`; the heavy study scripts
additionally require `numpy` and `easygdf`.  See
[configuration.md](configuration.md), [status.md](status.md), and the
plain-language reliability boundaries in
[spacecharge3d-tree-error.md](spacecharge3d-tree-error.md) before selecting
production parameters.
