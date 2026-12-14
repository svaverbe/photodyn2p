"""Copy exoplanetpie's requirements.txt (UTF-16 or UTF-8) to a UTF-8 file without the packages that are
installed in another way by build_exe.bat. Usage: python filter_requirements.py IN OUT name1 name2 ..."""
import re
import sys

src, dst, skip = sys.argv[1], sys.argv[2], {s.lower().replace("_", "-") for s in sys.argv[3:]}
raw = open(src, "rb").read()
text = raw.decode("utf-16") if raw[:2] in (b"\xff\xfe", b"\xfe\xff") else raw.decode("utf-8-sig")
keep, dropped = [], []
for line in text.splitlines():
    name = re.split(r"[=<>!~\[; ]", line.strip(), maxsplit=1)[0].lower().replace("_", "-")
    (dropped if name in skip else keep).append(line.strip())
open(dst, "w", encoding="utf-8").write("\n".join(l for l in keep if l) + "\n")
print(f"{len(keep)} requirements kept; installed separately: {', '.join(dropped) or 'none'}")
