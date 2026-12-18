import re, pathlib, json, sys
root = pathlib.Path("/mnt/c/Program Files/General Particle Tracer/elems/sources")
proj = (root/"gptelems.vcxproj").read_text(encoding="utf-8", errors="replace")
inc = re.findall(r'<ClCompile Include="([^"]+)"', proj)
print("vcxproj ClCompile entries:", len(inc))
files = sorted(root.rglob("*.c"))
print("actual .c files:", len(files))
defs=[]
miss=[]
for f in files:
    t=f.read_text(encoding="latin-1")
    names=re.findall(r'\bvoid\s+([A-Za-z_]\w*)_init\s*\(', t)
    if not names: miss.append(str(f))
    for n in names: defs.append((n, str(f.relative_to(root)).replace("\\","/")))
print("init definitions:", len(defs), "files without:", len(miss))
for m in miss: print("NOINIT:", m)
for n, rel in sorted(defs):
    print(f"{n}\t{rel}")
