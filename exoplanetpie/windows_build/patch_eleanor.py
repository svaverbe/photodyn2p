"""eleanor 2.0.5 imports CircularAperture, RectangularAperture, aperture_photometry and MMMBackground from the top
level of photutils; photutils 2.x has them only in its sub-packages (photutils.aperture, photutils.background), so
`import eleanor` fails. This script changes those imports in the installed eleanor (idempotent)."""
import importlib.util
import os

spec = importlib.util.find_spec("eleanor")
if spec is None or not spec.submodule_search_locations:
    raise SystemExit("eleanor is not installed")
folder = list(spec.submodule_search_locations)[0]
fixes = {
    "from photutils import CircularAperture, RectangularAperture, aperture_photometry":
        "from photutils.aperture import CircularAperture, RectangularAperture, aperture_photometry",
    "from photutils import MMMBackground": "from photutils.background import MMMBackground",
}
for name in sorted(os.listdir(folder)):
    if not name.endswith(".py"):
        continue
    path = os.path.join(folder, name)
    text = open(path, encoding="utf-8").read()
    new = text
    for old, rep in fixes.items():
        new = new.replace(old, rep)
    if new != text:
        open(path, "w", encoding="utf-8").write(new)
        print(f"patched {path}")
print("eleanor imports OK for photutils 2.x")
