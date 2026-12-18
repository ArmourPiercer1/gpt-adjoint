import sys
from pypdf import PdfReader
src, dst = sys.argv[1], sys.argv[2]
r = PdfReader(src)
out = []
for i, p in enumerate(r.pages, 1):
    try:
        t = p.extract_text() or ""
    except Exception as e:
        t = f"[extract error: {e}]"
    out.append(f"\n===== PAGE {i} =====\n{t}")
open(dst, "w", encoding="utf-8").write("".join(out))
print(f"{src}: {len(r.pages)} pages -> {dst}")
