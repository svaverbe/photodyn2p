#!/usr/bin/env bash
# setup_wsl.sh - install exoplanetpie with the photodyn module under WSL (Ubuntu) or Linux.
#
#   git clone -b nplanet https://github.com/svaverbe/photodyn2p.git ~/photodyn2p
#   bash ~/photodyn2p/exoplanetpie/setup_wsl.sh /mnt/d/exoplanetpie
#
# The argument is the exoplanetpie folder (the Python source of exoplanetpie, with ExoPlanetPie.py and
# requirements.txt), on the Windows disk (/mnt/c/..., /mnt/d/...) or in the Linux home folder.
#
# What it does (safe to run again; finished steps are skipped):
#   1. Linux packages that Qt (PySide6) and the compilers need (sudo apt-get; skip with --no-apt);
#   2. conda: uses the conda that is there, otherwise installs Miniforge in ~/miniforge3;
#   3. a conda environment (default name: epp) with Python 3.12;
#   4. the packages of exoplanetpie (its requirements.txt without the Windows-only packages) and those of photodyn
#      (ttvfast, rebound, celerite2, emcee, ...); on Linux ttvfast and ultranest compile with gcc;
#   5. a correction of eleanor for photutils 2.x (eleanor would not import otherwise);
#   6. the photodyn module into exoplanetpie (install_photodyn_module.py) and the photodyn scripts into the
#      folder photodyn/ inside exoplanetpie, where the photodyn window finds them;
#   7. a command `exoplanetpie` (in ~/.local/bin) that starts the program;
#   8. a test: all imports, and ln p of the synthetic example of the help.
#
# After a `git pull` of photodyn2p: run this script again to update the module and the scripts.
#
# Options:  --env NAME   name of the conda environment (default epp)
#           --no-apt     do not install Linux packages (no sudo needed; for a machine that already has them)
set -euo pipefail

ENV_NAME=epp
APT=1
EPP=""
while [ $# -gt 0 ]; do
  case "$1" in
    --env) ENV_NAME="$2"; shift 2 ;;
    --no-apt) APT=0; shift ;;
    -h|--help) sed -n '2,27p' "$0"; exit 0 ;;
    *) EPP="$1"; shift ;;
  esac
done
if [ -z "$EPP" ]; then
  echo "usage: bash setup_wsl.sh [--env NAME] [--no-apt] /path/to/exoplanetpie"; exit 1
fi
EPP="$(cd "$EPP" && pwd)"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"        # .../photodyn2p/exoplanetpie
PHOTODYN="$(cd "$HERE/.." && pwd)"                            # .../photodyn2p
[ -f "$EPP/ExoPlanetPie.py" ] || { echo "no ExoPlanetPie.py in $EPP"; exit 1; }
[ -f "$EPP/requirements.txt" ] || { echo "no requirements.txt in $EPP"; exit 1; }
[ -f "$PHOTODYN/photodyn2p.py" ] || { echo "photodyn2p.py not found in $PHOTODYN"; exit 1; }
step() { echo; echo "=== $*"; }

step "1. Linux packages"
if [ "$APT" = 1 ] && command -v apt-get >/dev/null; then
  sudo apt-get update -qq
  sudo apt-get install -y -qq build-essential git curl wslu \
    libgl1 libegl1 libglib2.0-0 libdbus-1-3 libfontconfig1 libxkbcommon0 libxkbcommon-x11-0 \
    libxcb-cursor0 libxcb-icccm4 libxcb-image0 libxcb-keysyms1 libxcb-randr0 libxcb-render-util0 \
    libxcb-shape0 libxcb-xinerama0 libxcb-xkb1 libxcb-xfixes0 libnss3 libxcomposite1 libxdamage1 \
    libxrandr2 libxtst6 libasound2t64 fonts-dejavu-core 2>/dev/null \
  || sudo apt-get install -y -qq build-essential git curl wslu libgl1 libegl1 libglib2.0-0 libdbus-1-3 \
    libfontconfig1 libxkbcommon0 libxkbcommon-x11-0 libxcb-cursor0 libxcb-icccm4 libxcb-image0 libxcb-keysyms1 \
    libxcb-randr0 libxcb-render-util0 libxcb-shape0 libxcb-xinerama0 libxcb-xkb1 libxcb-xfixes0 libnss3 \
    libxcomposite1 libxdamage1 libxrandr2 libxtst6 fonts-dejavu-core
else
  echo "skipped"
fi

step "2. conda"
if command -v conda >/dev/null; then
  CONDA_BASE="$(conda info --base)"
elif [ -x "$HOME/miniforge3/bin/conda" ]; then
  CONDA_BASE="$HOME/miniforge3"
else
  echo "installing Miniforge in ~/miniforge3 ..."
  curl -fsSL -o /tmp/miniforge.sh \
    "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-$(uname -m).sh"
  bash /tmp/miniforge.sh -b -p "$HOME/miniforge3"
  rm -f /tmp/miniforge.sh
  CONDA_BASE="$HOME/miniforge3"
  "$CONDA_BASE/bin/conda" init bash >/dev/null || true
fi
# shellcheck disable=SC1091
source "$CONDA_BASE/etc/profile.d/conda.sh"
echo "conda: $CONDA_BASE"

step "3. environment $ENV_NAME (Python 3.12)"
if grep -qx "$ENV_NAME" <<< "$(conda env list | awk '{print $1}')"; then
  echo "exists"
else
  conda create -y -n "$ENV_NAME" -c conda-forge python=3.12
fi
conda activate "$ENV_NAME"
python -m pip install --upgrade pip -q

step "4. packages"
REQ="$(mktemp --suffix=.txt)"
# requirements.txt of exoplanetpie (UTF-16 or UTF-8) without the packages that exist only on Windows or are not
# needed here (PyInstaller builds the .exe)
python "$HERE/windows_build/filter_requirements.py" "$EPP/requirements.txt" "$REQ" \
  pywin32 pywin32-ctypes pyinstaller pyinstaller-hooks-contrib pefile
python -m pip install -r "$REQ"
rm -f "$REQ"
python -m pip install ttvfast rebound celerite2 emcee h5py corner batman-package psutil

step "5. eleanor and photutils 2.x"
python "$HERE/windows_build/patch_eleanor.py"

step "6. photodyn module and scripts"
python "$HERE/install_photodyn_module.py" "$EPP"
mkdir -p "$EPP/photodyn"
for f in photodyn2p.py perturber_search.py photodyn_dynamics.py chain_diagnostics.py photodyn_launch.py; do
  cp -f "$PHOTODYN/$f" "$EPP/photodyn/"
done
if [ -d "$HERE/test_data" ]; then
  mkdir -p "$EPP/photodyn/test_data"
  cp -Rf "$HERE/test_data/." "$EPP/photodyn/test_data/"
  cp -f "$PHOTODYN/examples_nplanet/example_2p_hidden/rv.dat" \
        "$PHOTODYN/examples_nplanet/example_2p_hidden/truth.json" "$EPP/photodyn/test_data/" 2>/dev/null || true
fi
echo "scripts in $EPP/photodyn"

step "7. command exoplanetpie"
mkdir -p "$HOME/.local/bin"
cat > "$HOME/.local/bin/exoplanetpie" <<EOF
#!/usr/bin/env bash
# start exoplanetpie (written by setup_wsl.sh)
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "$ENV_NAME"
cd "$EPP"
exec python ExoPlanetPie.py "\$@"
EOF
chmod +x "$HOME/.local/bin/exoplanetpie"
case ":$PATH:" in
  *":$HOME/.local/bin:"*) ;;
  *) echo 'export PATH="$HOME/.local/bin:$PATH"' >> "$HOME/.bashrc"
     echo "$HOME/.local/bin added to PATH in ~/.bashrc (open a new terminal)" ;;
esac

step "8. test"
python -c "import PySide6, numpy, scipy, astropy, lightkurve, batman, ttvfast, rebound, celerite2, emcee, h5py, \
eleanor, ultranest, exotethys; from scipy.stats import qmc; \
import numpy as np; p = qmc.Sobol(3, seed=1).random(8); assert len(np.unique(p, axis=0)) == 8; print('imports OK')"
EX="$PHOTODYN/examples_nplanet/example_3p_2tr1nt"      # three planets, two of them transiting
if [ -f "$EX/config.json" ]; then
  LNP="$(cd "$EX" && python "$PHOTODYN/photodyn2p.py" config.json --eval-only --nproc 1 2>/dev/null \
         | sed -n 's/^Start: lnP = //p')"
  if [ "$LNP" = "-101803.37" ]; then
    echo "photodyn: ln p of example_3p_2tr1nt = $LNP, as expected"
  else
    echo "photodyn: ln p of example_3p_2tr1nt = '$LNP', expected -101803.37: check the installation"
  fi
fi

echo
echo "Done. Start the program with:   exoplanetpie"
echo "(or: conda activate $ENV_NAME; cd $EPP; python ExoPlanetPie.py)"
echo "In the photodyn window, 'photodyn folder' should show $EPP/photodyn."
