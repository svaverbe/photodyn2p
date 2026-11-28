#!/usr/bin/env python3
"""
fix_help_links.py - make the '?' help buttons of exoplanetpie work under WSL (and Linux).

    python fix_help_links.py /path/to/exoplanetpie

Copies open_help.py into the exoplanetpie folder and replaces, in the Python files of that folder,
    QDesktopServices.openUrl(QUrl.fromLocalFile("./help_X.html"))
by
    open_help("./help_X.html")
(with 'from open_help import open_help' added after the first import). On Windows nothing changes in practice;
under WSL the help pages open in the Windows browser. Backups *.py.before_helpfix; line endings and encoding are
kept; safe to run again.
"""
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PAT = re.compile(r'QDesktopServices\.openUrl\(\s*QUrl\.fromLocalFile\(\s*("[^"]+"|\'[^\']+\')\s*\)\s*\)')


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    epp = os.path.abspath(sys.argv[1])
    if not os.path.isfile(os.path.join(epp, "ExoPlanetPie.py")):
        raise SystemExit(f"ExoPlanetPie.py not found in {epp}")
    shutil.copy(os.path.join(HERE, "open_help.py"), os.path.join(epp, "open_help.py"))
    print("copied open_help.py")
    n_files = n_calls = 0
    for name in sorted(os.listdir(epp)):
        path = os.path.join(epp, name)
        if not name.endswith(".py") or name in ("open_help.py", "fix_help_links.py") or not os.path.isfile(path):
            continue
        raw = open(path, "rb").read()
        try:
            s, enc = raw.decode("utf-8"), "utf-8"
        except UnicodeDecodeError:
            s, enc = raw.decode("latin-1"), "latin-1"
        if not PAT.search(s):
            continue
        nl = "\r\n" if "\r\n" in s else "\n"
        t, k = PAT.subn(lambda m: f"open_help({m.group(1)})", s)
        if "from open_help import open_help" not in t:
            lines = t.split(nl)
            i = next(j for j, l in enumerate(lines) if l.startswith(("import ", "from ")))
            lines.insert(i, "from open_help import open_help")
            t = nl.join(lines)
        compile(t, path, "exec")
        if not os.path.exists(path + ".before_helpfix"):
            shutil.copy(path, path + ".before_helpfix")
        open(path, "wb").write(t.encode(enc))
        n_files += 1
        n_calls += k
        print(f"  {name}: {k} help link(s)")
    if n_files:
        print(f"{n_calls} help links in {n_files} files now use open_help (backups *.before_helpfix)")
    else:
        print("no QDesktopServices help links left: nothing to change")


if __name__ == "__main__":
    main()
