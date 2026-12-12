#!/usr/bin/env python3
"""
install_photodyn_module.py - add the PhotoDyn module to an exoplanetpie installation.

    python install_photodyn_module.py /path/to/exoplanetpie

1. copies PhotoDyn.py, photodyn_adapters.py, photodyn_cloud.py and photodyn_launch.py (from the folder of this
   script) into the exoplanetpie folder;
2. adds to ExoPlanetPie.py: the import, a menu item "Photodynamics (photodyn)" in the DashBoard menu and the
   function PhotoDyn_Open (same pattern as TTV_Open), and at the top of the file (and at the start of
   `if __name__ == "__main__":`) the calls that a frozen program (PyInstaller .exe) needs to run the photodyn
   scripts and their worker processes without loading the whole program (multiprocessing.freeze_support() and
   photodyn_launch.dispatch(); they do nothing in a normal start). A backup
   ExoPlanetPie.py.before_photodyn is written first.
3. adds to DashBoard.py three lines that show "STEP 5 : Photodynamical Modelling" with a button Photodynamics
   and a '?' help button on the DashBoard (after STEP 4); backup DashBoard.py.before_photodyn. ui_DashBoard.py is
   not changed.
4. documentation: copies help_PhotoDyn.ipynb / .html and the figures help_figures/PhotoDyn_*.png, and adds
   "6. Photodynamical Modelling" to the overview help_ExoPlanetPie.ipynb (backup .before_photodyn); the HTML of
   the overview is regenerated if nbconvert is installed.
Safe to run again: parts that are already present are left alone. Line endings and encoding of
ExoPlanetPie.py are kept.
"""
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def read_text(path):
    raw = open(path, "rb").read()
    try:
        return raw.decode("utf-8"), "utf-8"
    except UnicodeDecodeError:
        return raw.decode("latin-1"), "latin-1"


def patch_dashboard(epp):
    path = os.path.join(epp, "DashBoard.py")
    if not os.path.isfile(path):
        print("DashBoard.py not found: dashboard button skipped (the menu item still works)")
        return
    s, enc = read_text(path)
    if "add_dashboard_step" in s:
        print("DashBoard.py already shows STEP 5: nothing to change")
        return
    nl = "\r\n" if "\r\n" in s else "\n"
    lines = s.split(nl)
    hits = [k for k, l in enumerate(lines) if ".clicked.connect" in l and "self.ouder." in l]
    if not hits:
        print("DashBoard.py: no button connections found; dashboard button skipped (use the menu item)")
        return
    k = hits[-1]
    ind = lines[k][:len(lines[k]) - len(lines[k].lstrip())]
    lines[k + 1:k + 1] = [ind + "# STEP 5: photodynamical modelling with photodyn (added by install_photodyn_module.py)",
                          ind + 'if hasattr(self.ouder, "PhotoDyn_Open"):',
                          ind + "    from PhotoDyn import add_dashboard_step",
                          ind + "    add_dashboard_step(self, self.ouder.PhotoDyn_Open)"]
    new = nl.join(lines)
    compile(new, path, "exec")
    backup = path + ".before_photodyn"
    if not os.path.exists(backup):
        shutil.copy(path, backup)
        print(f"backup: {backup}")
    open(path, "wb").write(new.encode(enc))
    print("DashBoard.py updated: STEP 5 with the button Photodynamics")


OVERVIEW_SECTION = (
    "### 6. Photodynamical Modelling\n"
    "With the mid-transit times of the TTV module, the orbits of all planets in the system can be computed with "
    "an N-body model (photodyn, using TTVFast), fitted to the mid-transit times or directly to the light curves "
    "(photodynamical fit). This gives the masses and orbits of the planets, also of planets "
    "that do not transit and are only seen through the TTVs they cause. See the help of that screen.\n\n"
    "<img src=\"./help_figures/PhotoDyn_dashboard.png\">\n\n\n")


def install_docs(epp):
    import glob
    import json
    import subprocess
    src = os.path.join(HERE, "help")
    if not os.path.isdir(src):
        print("help/ not found next to the installer: documentation skipped")
        return
    for f in ("help_PhotoDyn.ipynb", "help_PhotoDyn.html"):
        shutil.copy(os.path.join(src, f), os.path.join(epp, f))
    os.makedirs(os.path.join(epp, "help_figures"), exist_ok=True)
    for f in glob.glob(os.path.join(src, "help_figures", "PhotoDyn_*.png")):
        shutil.copy(f, os.path.join(epp, "help_figures", os.path.basename(f)))
    print("copied the help page help_PhotoDyn (.ipynb, .html) and its figures")
    ov = os.path.join(epp, "help_ExoPlanetPie.ipynb")
    if not os.path.isfile(ov):
        print("help_ExoPlanetPie.ipynb not found: overview not changed")
        return
    nb = json.load(open(ov, encoding="utf-8"))
    old = "an N-body model (photodyn, using TTVFast). This gives"
    new = ("an N-body model (photodyn, using TTVFast), fitted to the mid-transit times or directly to the light curves "
           "(photodynamical fit). This gives")
    if any("Photodynamical Modelling" in "".join(c.get("source", "")) for c in nb.get("cells", [])):
        hit = [c for c in nb["cells"] if old in "".join(c.get("source", ""))]
        if not hit:
            print("help_ExoPlanetPie.ipynb already up to date")
            return
        for c in hit:                            # first version of the section: add the light-curve fit
            c["source"] = "".join(c["source"]).replace(old, new).splitlines(keepends=True)
        with open(ov, "w", encoding="utf-8") as fh:
            json.dump(nb, fh, indent=1, ensure_ascii=False)
            fh.write("\n")
        print("help_ExoPlanetPie.ipynb: section 6 updated (light-curve fit)")
        r = subprocess.run([sys.executable, "-m", "nbconvert", "--to", "html", ov], capture_output=True, text=True)
        print("help_ExoPlanetPie.html regenerated" if r.returncode == 0 else
              "help_ExoPlanetPie.html NOT regenerated: run 'jupyter nbconvert --to html help_ExoPlanetPie.ipynb'")
        return
    done = False
    for c in nb["cells"]:
        txt = "".join(c.get("source", ""))
        if "### 6. Console" in txt:
            txt = txt.replace("### 6. Console", OVERVIEW_SECTION + "### 7. Console", 1)
            c["source"] = txt.splitlines(keepends=True)
            done = True
            break
    if not done:
        print("help_ExoPlanetPie.ipynb: section '### 6. Console' not found; overview not changed")
        return
    if not os.path.exists(ov + ".before_photodyn"):
        shutil.copy(ov, ov + ".before_photodyn")
    with open(ov, "w", encoding="utf-8") as fh:
        json.dump(nb, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    print("help_ExoPlanetPie.ipynb: added '6. Photodynamical Modelling'")
    r = subprocess.run([sys.executable, "-m", "nbconvert", "--to", "html", ov], capture_output=True, text=True)
    if r.returncode == 0:
        print("help_ExoPlanetPie.html regenerated")
    else:
        print("help_ExoPlanetPie.html NOT regenerated (nbconvert missing?): run "
              "'pip install nbconvert' and 'jupyter nbconvert --to html help_ExoPlanetPie.ipynb'")


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    epp = os.path.abspath(sys.argv[1])
    main_py = os.path.join(epp, "ExoPlanetPie.py")
    if not os.path.isfile(main_py):
        raise SystemExit(f"ExoPlanetPie.py not found in {epp}")
    for f in ("PhotoDyn.py", "photodyn_adapters.py", "photodyn_cloud.py", "photodyn_launch.py"):
        shutil.copy(os.path.join(HERE, f), os.path.join(epp, f))
        print(f"copied {f}")

    raw = open(main_py, "rb").read()
    enc = "utf-8"
    try:
        s = raw.decode("utf-8")
    except UnicodeDecodeError:
        enc, s = "latin-1", raw.decode("latin-1")
    nl = "\r\n" if "\r\n" in s else "\n"
    lines = s.split(nl)
    changed = False

    if not any("photodyn: early dispatch" in l for l in lines):
        lines[0:0] = ["import sys                                                            # photodyn: early dispatch",
                      'if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] in ("--photodyn-script",',
                      '                                                                     "--multiprocessing-fork"):',
                      "    import multiprocessing",
                      "    multiprocessing.freeze_support()      # a worker process of a photodyn pool (frozen .exe)",
                      "    import photodyn_launch",
                      "    photodyn_launch.dispatch()            # a photodyn script started by the frozen .exe",
                      ""]
        changed = True

    if not any("photodyn_launch.dispatch()" in l for l in lines):
        k = next((k for k, l in enumerate(lines) if l.strip() in ('if __name__ == "__main__":',
                                                                    "if __name__ == '__main__':")), None)
        if k is None:
            print("note: no `if __name__ == '__main__':` in ExoPlanetPie.py; add photodyn_launch.dispatch() by hand "
                  "for a frozen program (see photodyn_launch.py)")
        else:
            ind = lines[k + 1][:len(lines[k + 1]) - len(lines[k + 1].lstrip())] or "    "
            lines[k + 1:k + 1] = [ind + "import multiprocessing",
                                  ind + "multiprocessing.freeze_support()      # photodyn worker processes in a frozen .exe",
                                  ind + "import photodyn_launch",
                                  ind + "photodyn_launch.dispatch()            # runs a photodyn script when started with --photodyn-script"]
            changed = True

    if not any(l.strip() == "from PhotoDyn import PhotoDyn" for l in lines):
        i = next(k for k, l in enumerate(lines) if l.strip().startswith("from TTV import TTV"))
        lines[i + 1:i + 1] = ["from PhotoDyn import PhotoDyn", "from PySide6.QtGui import QAction"]
        changed = True
        print("added the import")

    if not any("self.actionPhotoDyn" in l for l in lines):
        j = next(k for k, l in enumerate(lines) if "self.ui.actionDashBoard.triggered.connect" in l)
        ind = lines[j][:len(lines[j]) - len(lines[j].lstrip())]
        lines[j + 1:j + 1] = [ind + "# photodynamical fits with photodyn (2-8 planets)",
                              ind + 'self.actionPhotoDyn = QAction("Photodynamics (photodyn)", self)',
                              ind + "self.actionPhotoDyn.triggered.connect(self.PhotoDyn_Open)",
                              ind + "self.ui.menuDashBoard.addAction(self.actionPhotoDyn)"]
        changed = True
        print("added the menu item (DashBoard -> Photodynamics (photodyn))")

    if not any(l.strip().startswith("def PhotoDyn_Open") for l in lines):
        k = next(n for n, l in enumerate(lines) if l.strip().startswith("def TTV_Open"))
        d = lines[k][:len(lines[k]) - len(lines[k].lstrip())]
        b = d + "   "
        lines[k:k] = [d + "def PhotoDyn_Open(self):",
                      b + "try:",
                      b + "   self.w_photodyn.showMaximized()",
                      b + "   self.w_photodyn.raise_()",
                      b + "   self.w_photodyn.setFocus()",
                      b + "except:",
                      b + "   sub_photodyn = QMdiSubWindow()",
                      b + "   self.w_photodyn = PhotoDyn(self)",
                      b + "   self.w_photodyn.Initialiseer()",
                      b + "   sub_photodyn.setWidget(self.w_photodyn)",
                      b + "   self.mdi.addSubWindow(sub_photodyn)",
                      b + "   sub_photodyn.showMaximized()",
                      ""]
        changed = True
        print("added the function PhotoDyn_Open")

    if changed:
        backup = main_py + ".before_photodyn"
        if not os.path.exists(backup):
            shutil.copy(main_py, backup)
            print(f"backup: {backup}")
        open(main_py, "wb").write(nl.join(lines).encode(enc))
        print("ExoPlanetPie.py updated")
    else:
        print("ExoPlanetPie.py already contains the PhotoDyn module: nothing to change")
    compile(nl.join(lines), main_py, "exec")
    patch_dashboard(epp)
    install_docs(epp)
    print("syntax check passed. Start exoplanetpie: DashBoard -> STEP 5 'Photodynamics' "
          "(or the menu DashBoard -> Photodynamics (photodyn)).")


if __name__ == "__main__":
    main()
