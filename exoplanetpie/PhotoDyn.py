"""
PhotoDyn.py - exoplanetpie module for photodynamical / TTV fits of 2-8 planets with photodyn (version 2).

Opened as an MDI sub-window from the main window (see PhotoDyn_Open in ExoPlanetPie.py). The user
  * enters the star and the planets: transiting planets with their exoplanetpie mid-time XML files, and
    non-transiting perturbers (with a period guess, or with 'search P' to let perturber_search.py find it);
  * writes a photodyn configuration (photodyn_adapters.build_config) in a work folder;
  * runs photodyn as a separate process (check of ln p at the start, prefit + maximum likelihood, or the
    perturber search) with a live log, and views the output files.
The computational core is photodyn (github.com/svaverbe/photodyn2p, branch nplanet); its location is set on
this window (photodyn folder) and remembered with QSettings.
"""
import json
import os
import re
import sys
import time

from PySide6.QtCore import QProcess, QProcessEnvironment, QSettings, Qt, QTimer
from PySide6.QtGui import QPixmap
from PySide6.QtCore import QRect, QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QFormLayout, QFrame, QGroupBox,
                               QToolButton, QScrollArea, QApplication, QDialog, QDialogButtonBox,
                               QHBoxLayout, QHeaderView, QLabel, QLineEdit, QListWidget, QMessageBox,
                               QPlainTextEdit, QPushButton, QSpinBox, QSplitter, QTableWidget, QTableWidgetItem,
                               QVBoxLayout, QWidget)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import photodyn_adapters as A  # noqa: E402
import photodyn_launch  # noqa: E402

COLS = ["Name", "Transiting", "P [d]", "Mid-times (XML)", "Mass unit", "Mass min", "Mass max", "b / cos i",
        "Search P", "Rp/R*"]
MODES = [("ttv", "Mid-transit times (+ RVs)"), ("photodyn", "Light curves: photodynamical (+ mid-times, RVs)")]
# Perturber search: (key, label, perturber_search.py arguments, explanation). Run times: example_2p_hidden
# (90 mid-times, 30 RVs, 24 candidate periods) on 8 CPUs; they scale roughly with 1 / Processes.
SEARCH_MODES = [
    ("thorough", "Thorough: + orbit orientation and ML fit (~2.5 h on 8 cores)", ["--geometry-grid", "3", "--ml"],
     "Screening of all candidate periods, then for the 3 best a grid over the orientation of the perturber's orbit "
     "(mutual inclination x tilt direction, 40 points, 2 short fits each) followed by a full fit with free "
     "orientation, and finally a maximum-likelihood fit of the winner (perturber_search/ml/).\n"
     "Finds the period AND a reliable mass and orbit of the perturber. Recommended."),
    ("quick", "Quick: period only (~1 h on 8 cores)", ["--refine", "2"],
     "Screening of all candidate periods, then a full fit of the 2 best with the orientation of the perturber's "
     "orbit fixed at the configured cos i.\n"
     "Finds the period and the resonance reliably, but the mass and the eccentricities can be far off. Use it for a "
     "first look, or when the period is all you need."),
]

STATE_FILE = "photodyn_window.json"         # window state, saved in the work folder with every configuration
DEFAULT_PRIOR = dict(bounds={}, ecc_max=0.5, b_max=1.0, imut_max=15.0)


def describe_param(name, ref, tags):
    """(description, unit, ln) of a photodyn fit parameter; ln: the parameter is the natural log of the value."""
    ln = name.startswith("ln_") or "_ln_" in name
    tag = name.rsplit("_", 1)[-1]
    seg = name.split("_", 1)[0][1:] if name[:1] == "s" and name.split("_", 1)[0][1:].isdigit() else None
    if name.startswith("P_"):
        return f"osculating period of {tag}", "d", ln
    if name.startswith(("ecosw_", "esinw_")):
        return f"{'e cos w' if name.startswith('ecosw') else 'e sin w'} of {tag}", "", ln
    if name.startswith("b_"):
        return f"impact parameter of {tag}", "", ln
    if name.startswith("cosi_"):
        return f"cos i of {tag} (non-transiting)", "", ln
    if name == "dOm":
        other = next(t for t in tags if t != ref)
        return f"node of {other} relative to {ref}", "deg", ln
    if name.startswith("dOm_"):
        return f"node of {tag} relative to {ref}", "deg", ln
    if name == "mstar":
        return "stellar mass (Gaussian prior; box = mean +- 6 sigma)", "Msun", ln
    if name == "rstar":
        return "stellar radius (Gaussian prior; box = mean +- 6 sigma)", "Rsun", ln
    if name.startswith("rp_"):
        return f"Rp/R* of {tag}", "", ln
    if name in ("q1", "q2"):
        return f"limb darkening {name} (Kipping)", "", ln
    if name == "ln_ttjit":
        return "extra mid-time jitter", "d", ln
    if name.startswith("rv_off_"):
        return f"RV offset, instrument {tag}", "m/s", ln
    if name.startswith("rv_ln_jit_"):
        return f"RV jitter, instrument {tag}", "m/s", ln
    where = f"segment {seg}" if seg else "RVs"
    for key, text, unit in (("ln_sig", "GP amplitude", ""), ("ln_Prot", "GP rotation period", "d"),
                            ("ln_Q0", "GP quality factor Q0", ""), ("ln_dQ", "GP quality difference dQ", ""),
                            ("f_gp", "GP mixing fraction", ""), ("ln_jit", "photometric jitter", ""),
                            ("F0", "flux offset", ""), ("_D", "dilution", "")):
        if key in name:
            return f"{text}, {where}", unit, ln
    return name, "", ln



def physical_cores():
    """Default number of processes: the physical cores (hyper-threads give little for this CPU-bound work)."""
    try:
        import psutil
        n = psutil.cpu_count(logical=False)
    except Exception:
        n = None
    if not n:
        n = max(1, (os.cpu_count() or 2) // 2)
    return max(1, int(n))

class PriorDialog(QDialog):
    """Prior ranges of all fit parameters: the general limits (eccentricity, impact parameter, mutual inclination of
    non-transiting planets) and a table with the box of every parameter (empty = photodyn default). Masses are set
    in the planet table, the phases are periodic: both are not listed."""

    def __init__(self, parent, info, prior, hidden):
        super().__init__(parent)
        self.setWindowTitle("Prior ranges")
        self.resize(900, 640)
        self.info, self.prior = info, prior
        v = QVBoxLayout(self)
        g = QGroupBox("General limits")
        f = QFormLayout(g)
        self.ecc_max = parent._dbl(prior["ecc_max"], 0.05, 0.95, 2)
        f.addRow("Maximum eccentricity (all planets)", self.ecc_max)
        self.b_max = parent._dbl(prior["b_max"], 0.1, 2.0, 2)
        f.addRow("Maximum |impact parameter| (transiting planets)", self.b_max)
        self.imut = parent._dbl(prior["imut_max"] if prior["imut_max"] is not None else 15.0, 1.0, 90.0, 1)
        self.imut_free = QCheckBox("no limit")
        self.imut_free.setChecked(prior["imut_max"] is None)
        self.imut_free.toggled.connect(lambda on: self.imut.setEnabled(not on))
        self.imut.setEnabled(prior["imut_max"] is not None)
        f.addRow("Maximum mutual inclination of non-transiting planets [deg]", parent._row(self.imut, self.imut_free))
        note = QLabel("Mutual inclination: relative to the orbit of the first transiting planet. Compact systems are "
                      "nearly flat; 15 deg is the default. A larger limit widens the orientation grid of the "
                      "<i>Thorough</i> perturber search (one grid row per 3 deg: 30 deg doubles its run time). "
                      "The prefit searches eccentricities up to about 0.4 whatever the maximum above.")
        note.setWordWrap(True)
        f.addRow(note)
        v.addWidget(g)

        self.rows = [r for r in info["params"] if not r["name"].startswith(("phi_", "log_q_")) and r["name"] not in hidden]
        tags = sorted({r["name"].rsplit("_", 1)[-1] for r in info["params"] if r["name"].startswith("P_")})
        self.table = QTableWidget(len(self.rows), 6)
        self.table.setHorizontalHeaderLabels(["Parameter", "Description", "Unit", "Default range", "Min", "Max"])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        for c in (4, 5):
            self.table.horizontalHeader().setSectionResizeMode(c, QHeaderView.Interactive)
            self.table.setColumnWidth(c, 100)
        ro = Qt.ItemIsSelectable | Qt.ItemIsEnabled
        for k, r in enumerate(self.rows):
            desc, unit, ln = describe_param(r["name"], info["ref"], tags)
            r["ln"] = ln
            for c, txt in enumerate((r["name"], desc + (" (log scale)" if ln else ""), unit, "")):
                it = QTableWidgetItem(txt)
                it.setFlags(ro)
                self.table.setItem(k, c, it)
            user = prior["bounds"].get(r["name"])
            for c, j in ((4, 0), (5, 1)):
                self.table.setItem(k, c, QTableWidgetItem("" if user is None else self._fmt(self._show(user[j], ln))))
        self._defaults()
        self.ecc_max.valueChanged.connect(self._defaults)
        self.b_max.valueChanged.connect(self._defaults)
        v.addWidget(QLabel("Fit parameters: leave Min / Max empty for the default range. Masses: columns Mass min / "
                           "Mass max of the planet table."))
        v.addWidget(self.table)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel | QDialogButtonBox.Reset)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        bb.button(QDialogButtonBox.Reset).setText("All defaults")
        bb.button(QDialogButtonBox.Reset).clicked.connect(self.reset)
        v.addWidget(bb)

    @staticmethod
    def _show(x, ln):
        import math
        return math.exp(x) if ln else x

    @staticmethod
    def _fmt(x):
        return f"{x:.6g}"

    def _default(self, r):
        lo, hi = r["default_lo"], r["default_hi"]
        if r["name"].startswith(("ecosw_", "esinw_")):        # default box follows the maximum eccentricity
            lo, hi = -self.ecc_max.value(), self.ecc_max.value()
        elif r["name"].startswith("b_"):
            lo, hi = (0.0 if r["name"] == "b_" + self.info["ref"] else -self.b_max.value()), self.b_max.value()
        return lo, hi

    def _defaults(self, *_):
        for k, r in enumerate(self.rows):
            lo, hi = self._default(r)
            self.table.item(k, 3).setText(f"{self._fmt(self._show(lo, r['ln']))} .. {self._fmt(self._show(hi, r['ln']))}")

    def reset(self):
        self.ecc_max.setValue(DEFAULT_PRIOR["ecc_max"])
        self.b_max.setValue(DEFAULT_PRIOR["b_max"])
        self.imut.setValue(DEFAULT_PRIOR["imut_max"])
        self.imut_free.setChecked(False)
        for k in range(len(self.rows)):
            self.table.item(k, 4).setText("")
            self.table.item(k, 5).setText("")

    def result_prior(self):
        """The prior ranges entered, or raise ValueError with a message."""
        import math
        bounds = {}
        for k, r in enumerate(self.rows):
            a, b = (self.table.item(k, c).text().strip() for c in (4, 5))
            if not (a or b):
                continue
            dlo, dhi = self._default(r)
            try:
                lo = (math.log(float(a)) if r["ln"] else float(a)) if a else dlo
                hi = (math.log(float(b)) if r["ln"] else float(b)) if b else dhi
            except ValueError:
                raise ValueError(f"{r['name']}: Min and Max must be numbers"
                                 f"{' > 0 (log scale)' if r['ln'] else ''}.")
            if not lo < hi:
                raise ValueError(f"{r['name']}: Min must be below Max.")
            bounds[r["name"]] = [lo, hi]
        keep = {n: v for n, v in self.prior["bounds"].items() if n not in {r["name"] for r in self.rows}}
        return dict(bounds={**keep, **bounds}, ecc_max=self.ecc_max.value(), b_max=self.b_max.value(),
                    imut_max=None if self.imut_free.isChecked() else self.imut.value())

    def accept(self):
        try:
            self.prior_out = self.result_prior()
        except ValueError as e:
            QMessageBox.warning(self, "Prior ranges", str(e))
            return
        super().accept()


class PhotoDyn(QWidget):
    def __init__(self, ouder=None):
        super().__init__()
        self.ouder = ouder
        self.ini = getattr(ouder, "ini", None)
        self.proc = None
        self.settings = QSettings("exoplanetpie", "PhotoDyn")
        self.prior = json.loads(json.dumps(DEFAULT_PRIOR))

    # ------------------------------------------------------------------------------------------------ UI
    def Initialiseer(self):
        self.setWindowTitle("Photodynamics (photodyn)")
        left = QVBoxLayout()

        g = QGroupBox("System and star")
        f = QFormLayout(g)
        self.name = QLineEdit("New system")
        f.addRow("System name", self.name)
        self.mstar, self.mstar_s = self._dbl(1.0, 0.05, 50, 3), self._dbl(0.05, 0.0, 5, 3)
        self.rstar, self.rstar_s = self._dbl(1.0, 0.05, 200, 3), self._dbl(0.03, 0.0, 20, 3)
        f.addRow("M* [Msun]  (mean, sigma)", self._row(self.mstar, self.mstar_s))
        f.addRow("R* [Rsun]  (mean, sigma)", self._row(self.rstar, self.rstar_s))
        arc = QPushButton("From NASA Exoplanet Archive...")
        arc.setToolTip("Look up the host star's mass and radius (all published references) in the NASA Exoplanet "
                       "Archive by the System name, and choose one to fill in the priors. Needs internet.")
        arc.clicked.connect(self.fetch_star)
        f.addRow("Star priors", arc)
        sv, ld = QPushButton("Save settings..."), QPushButton("Load settings...")
        sv.setToolTip("Save everything on this window (planets, files, settings, prior ranges) to a file. It is also "
                      f"saved automatically as {STATE_FILE} in the work folder whenever the configuration is written.")
        ld.setToolTip(f"Load the settings of an earlier session ({STATE_FILE} in its work folder).")
        sv.clicked.connect(self.save_state_as)
        ld.clicked.connect(self.load_state_from)
        f.addRow("Window settings", self._row(sv, ld))
        left.addWidget(g)

        g = QGroupBox("Planets (2-8; the first is the reference planet)")
        v = QVBoxLayout(g)
        self.table = QTableWidget(0, len(COLS))
        self.table.setHorizontalHeaderLabels(COLS)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(3, QHeaderView.Stretch)
        self.table.setMinimumHeight(170)
        v.addWidget(self.table)
        b = QHBoxLayout()
        for text, slot in (("Add planet from exoplanetpie...", self.add_from_csv),
                           ("Add transiting planet", lambda: self.add_row(transiting=True)),
                           ("Add non-transiting perturber", lambda: self.add_row(transiting=False)),
                           ("Mid-times XML...", self.browse_xml), ("Remove", self.remove_row)):
            btn = QPushButton(text)
            btn.clicked.connect(slot)
            b.addWidget(btn)
        v.addLayout(b)
        left.addWidget(g)

        g = QGroupBox("What to fit")
        f = QFormLayout(g)
        self.mode = QComboBox()
        for key, text in MODES:
            self.mode.addItem(text, key)
        self.mode.currentIndexChanged.connect(self._mode_changed)
        f.addRow("Fit", self.mode)
        self.lc_box = QGroupBox("Light curves (photodynamical mode)")
        lv = QVBoxLayout(self.lc_box)
        self.lc_list = QListWidget()
        self.lc_list.setMaximumHeight(90)
        lv.addWidget(self.lc_list)
        hb = QHBoxLayout()
        for text, slot in (("Add downloaded light curves...", self.add_lightcurves), ("Remove", self.remove_lightcurve)):
            btn = QPushButton(text)
            btn.clicked.connect(slot)
            hb.addWidget(btn)
        lv.addLayout(hb)
        lf = QFormLayout()
        self.lc_gp = QCheckBox("Gaussian process for the stellar variability")
        self.lc_gp.setChecked(True)
        lf.addRow(self.lc_gp)
        self.gp_share = QComboBox()
        self.gp_share.addItem("per segment (sector or quarter)", "segment")
        self.gp_share.addItem("shared by all segments", "all")
        self.gp_share.setToolTip(
            "Parameters of the Gaussian process (amplitude, rotation period, Q0, dQ, mixing fraction f).\n"
            "Per segment: five parameters for every segment (14 segments = 70 parameters), which makes the MCMC slow.\n"
            "Shared: one set for the whole light curve, since the star is the same; the jitter and the offset F0 stay\n"
            "per segment. Recommended for the MCMC; the planets barely depend on this choice.")
        lf.addRow("GP parameters", self.gp_share)
        self.gp_fix_dq = QCheckBox("fix dQ (ln dQ = 0): the second harmonic as damped as the first")
        self.gp_fix_dq.setToolTip("ln dQ is rarely constrained by the data (it spreads over its whole range in an "
                                  "MCMC); fixing it removes one parameter (or one per segment).")
        lf.addRow("", self.gp_fix_dq)
        self.lc_gp.toggled.connect(self.gp_share.setEnabled)
        self.lc_gp.toggled.connect(self.gp_fix_dq.setEnabled)
        self.prot_lo, self.prot_hi = self._dbl(1.0, 0.1, 100, 1), self._dbl(30.0, 0.2, 200, 1)
        lf.addRow("Rotation period range [d]", self._row(self.prot_lo, self.prot_hi))
        self.dilution = QComboBox()
        self.dilution.addItems(["fixed", "free"])
        lf.addRow("Dilution", self.dilution)
        self.lc_window = self._dbl(12.0, 0.0, 240.0, 1)
        self.lc_window.setToolTip("Only the light-curve points within this many hours of a measured mid-time (the "
                                  "mid-time XML files) are fitted; 0 = the whole light curve. Long, dense light curves "
                                  "(Kepler 60 s, TESS 20 s) make every evaluation slow; a window of 2-3 transit "
                                  "durations keeps the transit and enough baseline.")
        lf.addRow("Window around transits [h] (0 = all)", self.lc_window)
        lv.addLayout(lf)
        f.addRow(self.lc_box)
        self.start = QLineEdit()
        self.start.setPlaceholderText("optional: start.json of an earlier fit (skips the global search)")
        f.addRow("Start file", self._browse_row(self.start, "Start file", "JSON (*.json)"))
        self.start_seed = QCheckBox("Seed a new global search with it (instead of skipping the search)")
        self.start_seed.setToolTip("Unticked: the fit starts from the start file and the prefit is skipped.\n"
                                   "Ticked: the prefit runs, with the start file as one member of its population. Use "
                                   "this after adding a planet (e.g. an outer planet seen in the RVs): the known "
                                   "planets start from their earlier solution, and the search finds the new one.")
        f.addRow("", self.start_seed)
        use = QPushButton("Use the last mid-time fit")
        use.clicked.connect(self.use_last_ttv)
        f.addRow("", use)
        left.addWidget(g)
        self._mode_changed()

        g = QGroupBox("Data and run settings")
        f = QFormLayout(g)
        self.rv = QLineEdit()
        f.addRow("RV file (optional)", self._browse_row(self.rv, "RV file", "Data (*.dat *.txt *.csv);;All (*)"))
        self.rv_jit = self._dbl(5.0, 0.0, 500, 1)
        f.addRow("RV jitter in the search [m/s]", self.rv_jit)
        self.floor = self._dbl(1.0, 0.0, 30, 2)
        f.addRow("Mid-time error floor [min]", self.floor)
        self.gens = QSpinBox(); self.gens.setRange(10, 5000); self.gens.setValue(200)
        f.addRow("Prefit generations", self.gens)
        self.ml_iter = QSpinBox(); self.ml_iter.setRange(50, 20000); self.ml_iter.setValue(400); self.ml_iter.setSingleStep(100)
        self.ml_restarts = QSpinBox(); self.ml_restarts.setRange(0, 20); self.ml_restarts.setValue(3)
        self.ml_iter.setToolTip("Maximum number of iterations of each step of the maximum-likelihood fit (step 2 and each "
                                "restart). Light-curve fits with many parameters may need 1000-2000.")
        self.ml_restarts.setToolTip("Maximum number of restarts after step 2 (each with a more accurate gradient). The "
                                    "restarts stop earlier when ln p improves by less than 0.05.")
        f.addRow("ML iterations per step, restarts", self._row(self.ml_iter, self.ml_restarts))
        self.nproc = QSpinBox(); self.nproc.setRange(1, 128); self.nproc.setValue(physical_cores())
        f.addRow("Processes", self.nproc)
        self.search_mode = QComboBox()
        for key, text, _args, tip in SEARCH_MODES:
            self.search_mode.addItem(text, key)
            self.search_mode.setItemData(self.search_mode.count() - 1, tip, Qt.ToolTipRole)
        i = self.search_mode.findData(self.settings.value("search_mode", "thorough"))
        self.search_mode.setCurrentIndex(max(0, i))
        self.search_mode.currentIndexChanged.connect(self._search_mode_changed)
        self._search_mode_changed()
        f.addRow("Perturber search", self.search_mode)
        self.prior_label = QLabel()
        pb = QPushButton("Edit...")
        pb.clicked.connect(self.edit_priors)
        f.addRow("Prior ranges", self._row(self.prior_label, pb))
        self._prior_summary()
        self.workdir = QLineEdit(self._default_workdir())
        f.addRow("Work folder", self._browse_row(self.workdir, "Work folder", None, folder=True))
        self.core = QLineEdit(self.settings.value("photodyn_folder", "") or default_photodyn_folder())
        f.addRow("photodyn folder", self._browse_row(self.core, "Folder with photodyn2p.py", None, folder=True))
        left.addWidget(g)

        g = QGroupBox("MCMC (uncertainties of the parameters and masses)")
        f = QFormLayout(g)
        self.mc_walkers = QSpinBox(); self.mc_walkers.setRange(0, 2000); self.mc_walkers.setValue(0)
        self.mc_walkers.setSpecialValueText("auto (4 x number of parameters)")
        f.addRow("Walkers", self.mc_walkers)
        self.mc_steps = QSpinBox(); self.mc_steps.setRange(100, 200000); self.mc_steps.setSingleStep(500)
        self.mc_steps.setValue(3000)
        f.addRow("Steps (per run)", self.mc_steps)
        self.mc_continue = QCheckBox("Continue the existing chain (if there is one)")
        self.mc_continue.setChecked(True)
        self.mc_continue.setToolTip("The chain is saved step by step in output_<mode>_mcmc/chain.h5. Checked: a new "
                                    "MCMC run adds its steps to it (also after Stop). Unchecked: the old chain is "
                                    "deleted and a new one starts from the fit.")
        f.addRow(self.mc_continue)
        lab = QLabel("Starts from the most recent fit of the chosen mode ('Prefit + ML', or the ML fit of the "
                     "perturber search), or from the start file above if there is none.")
        lab.setWordWrap(True)
        f.addRow(lab)
        exp_btn = QPushButton("Export for cloud (Kaggle)...")
        exp_btn.setToolTip("Pack this MCMC run (with the settings above, the data and the chain to continue) into one "
                           "zip with a runner and a Kaggle notebook, to run it in the cloud. See the help page.")
        exp_btn.clicked.connect(self.export_cloud)
        imp_btn = QPushButton("Import cloud results...")
        imp_btn.setToolTip("Put the results zip of a cloud run (results_output_..._mcmc.zip) into the work folder.")
        imp_btn.clicked.connect(self.import_cloud)
        f.addRow(self._row(exp_btn, imp_btn))
        left.addWidget(g)

        g = QGroupBox("Long-term dynamics (stability, chaos, resonant angles)")
        f = QFormLayout(g)
        self.dyn_src = QComboBox()
        self.dyn_src.setToolTip("Fit result to integrate: an output folder with start.json (the best fit). An MCMC "
                                "folder also allows posterior samples.")
        ref = QPushButton("Refresh")
        ref.clicked.connect(self.refresh_dyn_sources)
        f.addRow("Solution", self._row(self.dyn_src, ref))
        self.dyn_years = QSpinBox(); self.dyn_years.setRange(100, 10_000_000); self.dyn_years.setSingleStep(10000)
        self.dyn_years.setValue(10000); self.dyn_years.setSuffix(" yr")
        self.dyn_years.setToolTip("Length of the integration (WHFast). About 1 s CPU per 300-1000 yr for three "
                                  "planets; slow secular angles need 10^4 yr or more.")
        f.addRow("Integration", self.dyn_years)
        self.dyn_samples = QSpinBox(); self.dyn_samples.setRange(0, 1000); self.dyn_samples.setValue(0)
        self.dyn_samples.setSpecialValueText("none (only the best fit)")
        self.dyn_samples.setToolTip("Also integrate this many random samples of the MCMC posterior (needs an MCMC "
                                    "folder); gives the fraction that is stable, regular and librating.")
        f.addRow("Posterior samples", self.dyn_samples)
        lab = QLabel("Integrates the solution with REBOUND (WHFast) and gives: stability, the MEGNO chaos indicator "
                     "(2 = regular), and for pairs near a mean-motion resonance the resonant angles (libration or "
                     "circulation), plus the secular angles. Needs: pip install rebound.")
        lab.setWordWrap(True)
        f.addRow(lab)
        dyn_btn = QPushButton("Long-term dynamics")
        dyn_btn.clicked.connect(self.run_dynamics)
        f.addRow(dyn_btn)
        self.dyn_btn = dyn_btn
        left.addWidget(g)

        b = QHBoxLayout()
        self.buttons = []
        for text, slot in (("Write configuration", self.write_config), ("Check ln p", self.run_check),
                           ("Prefit + ML", self.run_fit), ("Perturber search", self.run_search),
                           ("MCMC", self.run_mcmc)):
            btn = QPushButton(text)
            btn.clicked.connect(slot)
            b.addWidget(btn)
            self.buttons.append(btn)
        self.buttons.append(self.dyn_btn)
        self.stop_btn = QPushButton("Stop")
        self.stop_btn.setEnabled(False)
        self.stop_btn.clicked.connect(self.stop)
        b.addWidget(self.stop_btn)
        left.addLayout(b)
        self.status = QLabel("not started")
        left.addWidget(self.status)

        right = QVBoxLayout()
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setStyleSheet("font-family: Consolas, 'DejaVu Sans Mono', monospace; font-size: 9pt;")
        right.addWidget(QLabel("Log"))
        right.addWidget(self.log, 3)
        right.addWidget(QLabel("Output files"))
        self.files = QListWidget()
        self.files.currentTextChanged.connect(self.show_file)
        self.files.itemDoubleClicked.connect(lambda it: open_local(os.path.join(self._wd(), it.text())))
        self.files.setToolTip("Click: preview. Double-click: open the file in the program of the system "
                              "(full size).")
        right.addWidget(self.files, 1)
        self.preview = QLabel()
        self.preview.setAlignment(Qt.AlignCenter)
        self.preview.setMinimumHeight(220)
        right.addWidget(self.preview, 3)

        lw, rw = QWidget(), QWidget()
        lw.setLayout(left)
        rw.setLayout(right)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(lw)
        sp = QSplitter()
        sp.addWidget(scroll)
        sp.addWidget(rw)
        sp.setSizes([800, 450])
        lay = QVBoxLayout(self)
        lay.addWidget(sp)
        self.restore_last_state()

    def fetch_star(self):
        """Fill the M* and R* priors from the NASA Exoplanet Archive (the user chooses the reference)."""
        name = self.name.text().strip()
        if not name or name == "New system":
            QMessageBox.information(self, "Photodynamics", "Type the host star's name in System name first "
                                    "(as the archive spells it, e.g. Kepler-88).")
            return
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            host, rows = A.fetch_star_rows(name)
        except Exception as err:
            QApplication.restoreOverrideCursor()
            QMessageBox.warning(self, "Photodynamics", str(err))
            return
        QApplication.restoreOverrideCursor()

        def fmt(v, e):
            if v != v:
                return "-"
            return f"{v:.3f} +- {e:.3f}" if e == e else f"{v:.3f} (no error)"

        dlg = QDialog(self)
        dlg.setWindowTitle(f"{host}: stellar mass and radius")
        lay = QVBoxLayout(dlg)
        lay.addWidget(QLabel(f"NASA Exoplanet Archive, Planetary Systems table, host {host}. Choose a reference; "
                             "the default parameter set of the archive is marked with *. sigma = mean of the upper "
                             "and lower error.", wordWrap=True))
        t = QTableWidget(len(rows), 3)
        t.setHorizontalHeaderLabels(["Reference", "M* [Msun]", "R* [Rsun]"])
        for i, r in enumerate(rows):
            for j, txt in enumerate([("* " if r["default"] else "") + r["ref"],
                                     fmt(r["mstar"], r["mstar_sig"]), fmt(r["rstar"], r["rstar_sig"])]):
                it = QTableWidgetItem(txt)
                it.setFlags(it.flags() & ~Qt.ItemIsEditable)
                t.setItem(i, j, it)
        t.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        t.setSelectionBehavior(QTableWidget.SelectRows)
        t.setSelectionMode(QTableWidget.SingleSelection)
        t.selectRow(0)
        t.doubleClicked.connect(dlg.accept)
        lay.addWidget(t)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(dlg.accept)
        bb.rejected.connect(dlg.reject)
        lay.addWidget(bb)
        dlg.resize(700, 320)
        if dlg.exec() != QDialog.Accepted or t.currentRow() < 0:
            return
        r = rows[t.currentRow()]
        done, missing = [], []
        for key, val_w, sig_w, label in (("mstar", self.mstar, self.mstar_s, "M*"), ("rstar", self.rstar, self.rstar_s, "R*")):
            if r[key] == r[key]:
                val_w.setValue(r[key])
                if r[key + "_sig"] == r[key + "_sig"] and r[key + "_sig"] > 0:
                    sig_w.setValue(r[key + "_sig"])
                    done.append(f"{label} = {r[key]:.3f} +- {r[key + '_sig']:.3f}")
                else:
                    done.append(f"{label} = {r[key]:.3f} (no error given; sigma left at {sig_w.value():.3f})")
            else:
                missing.append(label)
        msg = f"From {r['ref']}:\n" + "\n".join(done)
        if missing:
            msg += f"\n\n{', '.join(missing)} not given by this reference; left unchanged."
        msg += ("\n\nNote: published errors are often statistical only. Model-dependent systematics are about "
                "4 % in radius and 5 % in mass (Tayar et al. 2022); consider a wider sigma.")
        QMessageBox.information(self, "Photodynamics", msg)

    def _dbl(self, val, lo, hi, dec):
        w = QDoubleSpinBox()
        w.setRange(lo, hi); w.setDecimals(dec); w.setValue(val); w.setSingleStep(10 ** -dec * 10)
        return w

    def _row(self, *ws):
        h = QHBoxLayout()
        for w in ws:
            h.addWidget(w)
        box = QWidget()
        box.setLayout(h)
        h.setContentsMargins(0, 0, 0, 0)
        return box

    def _browse_row(self, edit, title, filt, folder=False):
        btn = QPushButton("...")
        btn.setFixedWidth(32)

        def pick():
            start = edit.text() or os.getcwd()
            if folder:
                p = QFileDialog.getExistingDirectory(self, title, start, QFileDialog.DontUseNativeDialog)
            else:
                p, _ = QFileDialog.getOpenFileName(self, title, os.path.dirname(start), filt,
                                                   options=QFileDialog.DontUseNativeDialog)
            if p:
                edit.setText(p)
        btn.clicked.connect(pick)
        return self._row(edit, btn)

    def _default_workdir(self):
        base = getattr(self.ini, "ttvfitterFolder", "") or os.path.expanduser("~")
        return os.path.abspath(os.path.join(base, "photodyn"))

    def _wd(self):
        """The work folder as an absolute path. exoplanetpie's folders are relative (./4_TTVFitter), and photodyn
        runs with the work folder as its current folder, so a relative path would be resolved twice."""
        t = self.workdir.text().strip()
        if not t:
            return ""
        a = os.path.abspath(os.path.expanduser(t))
        if a != t:
            self.workdir.setText(a)
        return a

    # --------------------------------------------------------------------------------------------- planets
    def add_row(self, transiting=True, name="", P=0.0, xml="", unit=None, mlo=None, mhi=None, geo=None, rp=None):
        if self.table.rowCount() >= 8:
            QMessageBox.warning(self, "Photodynamics", "photodyn supports at most 8 planets.")
            return
        r = self.table.rowCount()
        self.table.insertRow(r)
        unit = unit or ("Mearth" if transiting else "Mjup")
        self.table.setItem(r, 0, QTableWidgetItem(name or ("b" if r == 0 else chr(ord("b") + r))))
        cb = QCheckBox(); cb.setChecked(transiting)
        self.table.setCellWidget(r, 1, cb)
        self.table.setItem(r, 2, QTableWidgetItem(f"{P:.6f}" if P else ""))
        self.table.setItem(r, 3, QTableWidgetItem(xml))
        uc = QComboBox(); uc.addItems(["Mearth", "Mjup"]); uc.setCurrentText(unit)
        self.table.setCellWidget(r, 4, uc)
        lo, hi = (0.5, 300.0) if unit == "Mearth" else (0.003, 5.0)
        self.table.setItem(r, 5, QTableWidgetItem(str(mlo if mlo is not None else lo)))
        self.table.setItem(r, 6, QTableWidgetItem(str(mhi if mhi is not None else hi)))
        self.table.setItem(r, 7, QTableWidgetItem(str(geo if geo is not None else (0.3 if transiting else 0.25))))
        sp = QCheckBox(); sp.setChecked(False); sp.setEnabled(not transiting)
        self.table.setCellWidget(r, 8, sp)
        self.table.setItem(r, 9, QTableWidgetItem(str(rp if rp is not None else (0.03 if transiting else ""))))
        cb.toggled.connect(lambda on, s=sp: (s.setEnabled(not on), s.setChecked(False) if on else None))

    def add_from_csv(self):
        start = os.path.join(os.path.dirname(os.path.abspath(sys.argv[0] or ".")), "planets")
        p, _ = QFileDialog.getOpenFileName(self, "exoplanetpie planet file", start, "Planet (*.csv)",
                                           options=QFileDialog.DontUseNativeDialog)
        if not p:
            return
        try:
            d = A.read_epp_planet(p)
        except Exception as e:
            QMessageBox.warning(self, "Photodynamics", f"Could not read {p}:\n{e}")
            return
        xml = ""
        mt = getattr(self.ini, "midtimesFolder", "")
        folder = os.path.join(mt, f"{d['name']}_midtimes") if mt else ""
        if folder and os.path.isdir(folder):
            xs = sorted(f for f in os.listdir(folder) if f.lower().endswith(".xml"))
            if len(xs) == 1:
                xml = os.path.join(folder, xs[0])
        self.add_row(True, d["name"], d["P"], xml, geo=d.get("b", 0.3), rp=d.get("rp", 0.03))
        if self.table.rowCount() == 1:
            self.name.setText(d["name"].rsplit(" ", 1)[0])

    def browse_xml(self):
        r = self.table.currentRow()
        if r < 0:
            QMessageBox.information(self, "Photodynamics", "Select a planet row first.")
            return
        name = self.table.item(r, 0).text()
        mt = getattr(self.ini, "midtimesFolder", "") or os.getcwd()
        start = os.path.join(mt, f"{name}_midtimes")
        p, _ = QFileDialog.getOpenFileName(self, f"Mid-times of {name}", start if os.path.isdir(start) else mt,
                                           "exoplanetpie mid-times (*.xml);;All (*)",
                                           options=QFileDialog.DontUseNativeDialog)
        if p:
            self.table.setItem(r, 3, QTableWidgetItem(p))

    def _search_mode_changed(self, *_):
        key = self.search_mode.currentData()
        self.search_mode.setToolTip(next(t for k, _l, _a, t in SEARCH_MODES if k == key))
        self.settings.setValue("search_mode", key)

    def _mode_changed(self, *_):
        self.lc_box.setEnabled(self.current_mode() == "photodyn")

    def add_lightcurves(self):
        raw = getattr(self.ini, "rawFilesFolder", "") or os.getcwd()
        star = self.name.text().split(" (")[0].strip()
        start = os.path.join(raw, f"{star}_download_data")
        paths, _ = QFileDialog.getOpenFileNames(self, "Light curves downloaded by exoplanetpie",
                                                start if os.path.isdir(start) else raw,
                                                "Light curves (*.csv);;All (*)", options=QFileDialog.DontUseNativeDialog)
        have = {self.lc_list.item(i).text() for i in range(self.lc_list.count())}
        for p in paths:
            if p not in have:
                self.lc_list.addItem(p)

    def remove_lightcurve(self):
        for it in self.lc_list.selectedItems():
            self.lc_list.takeItem(self.lc_list.row(it))

    def use_last_ttv(self):
        p = os.path.join(self._wd(), "output_ttv", "start.json")
        if os.path.isfile(p):
            self.start.setText(p)
        else:
            QMessageBox.information(self, "Photodynamics", f"No mid-time fit found yet:\n{p}\n\nRun 'Prefit + ML' in "
                                    "the mode 'Mid-transit times' first.")

    def remove_row(self):
        r = self.table.currentRow()
        if r >= 0:
            self.table.removeRow(r)

    def planets(self):
        out = []
        for r in range(self.table.rowCount()):
            tr = self.table.cellWidget(r, 1).isChecked()
            txt = lambda c: (self.table.item(r, c).text().strip() if self.table.item(r, c) else "")  # noqa: E731
            P = float(txt(2) or 0)
            geo = float(txt(7) or (0.3 if tr else 0.25))
            p = dict(name=txt(0) or f"p{r}", transiting=tr, P=P, mass_unit=self.table.cellWidget(r, 4).currentText(),
                     mass_bounds=[float(txt(5)), float(txt(6))], search=self.table.cellWidget(r, 8).isChecked())
            if tr:
                p.update(b=geo, midtimes_xml=txt(3) or None, rp=float(txt(9) or 0.03))
            else:
                p["cosi"] = geo
            out.append(p)
        return out

    # ------------------------------------------------------------------------------------------- actions
    def current_mode(self):
        return self.mode.currentData()

    def write_config(self, quiet=False, mode=None, start=None, mcmc=None):
        """Write config.json; start / mcmc override the start file and add MCMC settings (MCMC run)."""
        mode = mode or self.current_mode()
        pls = self.planets()
        if not 2 <= len(pls) <= 8:
            QMessageBox.warning(self, "Photodynamics", "Enter 2 to 8 planets.")
            return None
        for p in pls:
            if p["P"] <= 0 and not p.get("search"):
                QMessageBox.warning(self, "Photodynamics", f"Planet {p['name']}: give a period or tick 'Search P'.")
                return None
        st = (start or self.start.text().strip())
        if st and not os.path.isfile(os.path.abspath(os.path.expanduser(st))):
            QMessageBox.warning(self, "Photodynamics", f"Start file not found:\n{st}\n\nChoose it with the "
                                "button next to the field, or clear the field.")
            return None
        for p in pls:                      # placeholder period for a perturber whose period will be searched
            if p["P"] <= 0:
                p["P"] = 1.0
        system = dict(name=self.name.text(), star=dict(mstar=[self.mstar.value(), self.mstar_s.value()],
                                                       rstar=[self.rstar.value(), self.rstar_s.value()]),
                      planets=pls, floor_min=self.floor.value(), rv_file=self.rv.text().strip() or None,
                      rv_jitter=self.rv_jit.value(), search=dict(maxiter=self.gens.value()),
                      optimize=dict(maxiter=self.ml_iter.value(), restarts=self.ml_restarts.value()), mode=mode,
                      start_json=start or self.start.text().strip() or None,
                      start_seed=(not start) and self.start_seed.isChecked(), mcmc=mcmc,
                      ecc_max=self.prior["ecc_max"], b_max=self.prior["b_max"], imut_max=self.prior["imut_max"],
                      bounds=dict(self.prior["bounds"]))
        if mode == "photodyn":
            lcs = [self.lc_list.item(i).text() for i in range(self.lc_list.count())]
            if not lcs:
                QMessageBox.warning(self, "Photodynamics", "Photodynamical mode: add at least one light curve.")
                return None
            system.update(lightcurves=lcs, gp=self.lc_gp.isChecked(), dilution=self.dilution.currentText(),
                          gp_share=self.gp_share.currentData(),
                          gp_fix=({"ln_dQ": 0.0} if self.gp_fix_dq.isChecked() else {}),
                          prot_bounds=[self.prot_lo.value(), self.prot_hi.value()], lc_window_h=self.lc_window.value())
        wd = self._wd()
        try:
            cfg, path = A.build_config(system, wd)
        except Exception as e:
            QMessageBox.warning(self, "Photodynamics", f"Could not write the configuration:\n{e}")
            return None
        self.cfg_path, self.cfg = path, cfg
        self.save_state(quiet=True)
        if not quiet:
            self.log.appendPlainText(f"configuration written: {path}")
        if cfg.get("photometry_note") and not quiet:
            self.log.appendPlainText("light curves: " + cfg["photometry_note"])
        return path

    def _prior_summary(self):
        p, d = self.prior, DEFAULT_PRIOR
        parts = []
        if p["bounds"]:
            parts.append(f"{len(p['bounds'])} parameter range(s) changed")
        if p["imut_max"] != d["imut_max"]:
            parts.append("mutual inclination: no limit" if p["imut_max"] is None else f"mutual inclination <= {p['imut_max']:g} deg")
        if p["ecc_max"] != d["ecc_max"]:
            parts.append(f"e < {p['ecc_max']:g}")
        if p["b_max"] != d["b_max"]:
            parts.append(f"|b| <= {p['b_max']:g}")
        self.prior_label.setText("; ".join(parts) if parts else "defaults (mutual inclination <= 15 deg, e < 0.5)")

    def edit_priors(self):
        """Ask photodyn for the fit parameters of the current configuration and their ranges, then edit them."""
        import subprocess
        cfg, core = self.write_config(quiet=True), self._core("photodyn2p.py")
        if not (cfg and core):
            return
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            r = subprocess.run(photodyn_launch.command_list(core, [cfg, "--list-params"]), cwd=self._wd(),
                               capture_output=True, text=True, timeout=300, env=photodyn_launch.environment())
        except Exception as e:
            r = None
            err = str(e)
        finally:
            QApplication.restoreOverrideCursor()
        line = next((ln for ln in (r.stdout.splitlines() if r else []) if ln.startswith("PARAMS_JSON ")), None)
        if line is None:
            err = (r.stdout[-1500:] + r.stderr[-1500:]) if r else err
            QMessageBox.warning(self, "Photodynamics", f"Could not read the fit parameters from photodyn:\n{err}")
            return
        info = json.loads(line[len("PARAMS_JSON "):])
        hidden = {"P_" + pc["name"] for p, pc in zip(self.planets(), self.cfg["planets"]) if p.get("search")}
        dlg = PriorDialog(self, info, self.prior, hidden)
        if dlg.exec() == QDialog.Accepted:
            self.prior = dlg.prior_out
            self._prior_summary()
            self.write_config(quiet=True)
            self.log.appendPlainText("prior ranges: " + self.prior_label.text())

    def _core(self, script):
        folder = self.core.text().strip()
        path = os.path.join(folder, script)
        if not os.path.isfile(path):
            QMessageBox.warning(self, "Photodynamics", f"{script} not found in the photodyn folder:\n{folder}")
            return None
        self.settings.setValue("photodyn_folder", folder)
        return path

    def _start(self, args, label):
        if self.proc is not None:
            return
        self.files.clear()
        self.preview.clear()
        self.run_label = label
        prog, full = photodyn_launch.command(args[0], args[1:])
        self.log.appendPlainText(f"\n$ {prog} {' '.join(full)}\n")
        self._logfile(f"\n===== {time.strftime('%Y-%m-%d %H:%M:%S')}  {label}\n$ {prog} {' '.join(full)}\n")
        # Stop: the window creates this file; photodyn and the perturber search check it (works on Windows too)
        self.stop_file = os.path.join(self._wd(), ".photodyn_stop")
        try:
            os.remove(self.stop_file)
        except OSError:
            pass
        self.proc = QProcess(self)
        env = QProcessEnvironment.systemEnvironment()
        env.insert("PHOTODYN_STOP_FILE", self.stop_file)
        env.insert("PYTHONUNBUFFERED", "1")
        env.insert("PYINSTALLER_SUPPRESS_SPLASH_SCREEN", "1")       # no splash screen for a frozen program's runs
        self.proc.setProcessEnvironment(env)
        self.proc.setWorkingDirectory(self._wd())
        self.proc.setProcessChannelMode(QProcess.MergedChannels)
        self.proc.readyReadStandardOutput.connect(self._read)
        self.proc.finished.connect(self._done)
        self.proc.start(prog, full)
        self.status.setText(f"running: {label}")
        for b in self.buttons:
            b.setEnabled(False)
        self.stop_btn.setEnabled(True)

    def run_check(self):
        cfg, core = self.write_config(quiet=True), self._core("photodyn2p.py")
        if cfg and core:
            self._start([core, cfg, "--eval-only", "--nproc", "1"], "check of ln p at the start")

    def run_fit(self):
        cfg, core = self.write_config(quiet=True), self._core("photodyn2p.py")
        if not (cfg and core):
            return
        if any(p.get("search") for p in self.planets()):
            QMessageBox.information(self, "Photodynamics", "A perturber has 'Search P': run the perturber search "
                                    "first, or give its period.")
            return
        if self.current_mode() == "photodyn" and not self.start.text().strip():
            ans = QMessageBox.question(
                self, "Photodynamics",
                "Photodynamical fit without a start file: the global search then uses only the mid-times, and every "
                "evaluation computes the full light curve (slow).\n\nRecommended: first fit the mid-times "
                "('Mid-transit times' mode), then use that result as start file ('Use the last mid-time fit').\n\n"
                "Continue anyway?")
            if ans != QMessageBox.StandardButton.Yes:
                return
        label = "photodynamical fit" if self.current_mode() == "photodyn" else "prefit + maximum likelihood"
        self._start([core, cfg, "--nproc", str(self.nproc.value())], label)

    def run_search(self):
        pls = self.planets()
        tags = [p["name"] for p in pls]
        cand = [i for i, p in enumerate(pls) if p.get("search")]
        if len(cand) != 1:
            QMessageBox.information(self, "Photodynamics", "Tick 'Search P' for exactly one non-transiting perturber.")
            return
        cfg, core = self.write_config(quiet=True, mode="ttv"), self._core("perturber_search.py")
        if not (cfg and core):
            return
        tag = self.cfg["planets"][cand[0]]["name"]
        key = self.search_mode.currentData()
        label, args, tip = next((lb, a, t) for k, lb, a, t in SEARCH_MODES if k == key)
        self._start([core, cfg, "--perturber", tag, *args, "--nproc", str(self.nproc.value()),
                     "--outdir", "perturber_search"], f"perturber search ({key}) for {tags[cand[0]]}")
        self.log.appendPlainText(f"perturber search: {label}\n{tip}\n")

    def mcmc_start_file(self, mode):
        """Start file of the MCMC: the most recent fit result of this mode (prefit + ML, or the ML fit of the
        perturber search in mode ttv), else the start file entered above. Returns (path, description)."""
        wd = self._wd()
        cand = [(os.path.join(wd, f"output_{mode}", "start.json"), "the last 'Prefit + ML' / fit")]
        if mode == "ttv":
            cand.append((os.path.join(wd, "perturber_search", "ml", "start.json"), "the ML fit of the perturber search"))
        cand = [(p, d) for p, d in cand if os.path.isfile(p)]
        if cand:
            return max(cand, key=lambda c: os.path.getmtime(c[0]))
        st = self.start.text().strip()
        if st and os.path.isfile(st):
            return st, "the start file entered above"
        return None, None

    def run_mcmc(self):
        mode = self.current_mode()
        start, what = self.mcmc_start_file(mode)
        if start is None:
            QMessageBox.information(self, "Photodynamics", "MCMC: there is no fit result yet for this mode. Run "
                                    "'Prefit + ML' (or the perturber search) first, or give a start file.")
            return
        mc = dict(enabled=True, steps=self.mc_steps.value(), nwalkers=self.mc_walkers.value())
        cfg, core = self.write_config(quiet=True, mode=mode, start=start, mcmc=mc), self._core("photodyn2p.py")
        if not (cfg and core):
            return
        outdir = f"output_{mode}_mcmc"
        chain = os.path.join(self._wd(), outdir, "chain.h5")
        if os.path.isfile(chain) and not self.mc_continue.isChecked():
            for f in (chain, chain + ".names.json"):
                if os.path.isfile(f):
                    os.remove(f)
            self.log.appendPlainText(f"old chain deleted: {chain}")
        self.log.appendPlainText(f"MCMC from {what}: {start}")
        self._start([core, cfg, "--mcmc", "--steps", str(self.mc_steps.value()), "--nproc", str(self.nproc.value()),
                     "--outdir", outdir], f"MCMC ({mode})")

    DYN_FOLDERS = ("output_ttv", "output_ttv_mcmc", "output_photodyn", "output_photodyn_mcmc",
                   os.path.join("perturber_search", "ml"))

    def refresh_dyn_sources(self, keep=None):
        keep = keep or self.dyn_src.currentText()
        wd = self._wd()
        have = [f for f in self.DYN_FOLDERS if os.path.isfile(os.path.join(wd, f, "start.json"))
                and os.path.isfile(os.path.join(wd, f, "config_used.json"))]
        have.sort(key=lambda f: -os.path.getmtime(os.path.join(wd, f, "start.json")))
        self.dyn_src.clear()
        self.dyn_src.addItems(have)
        if keep in have:
            self.dyn_src.setCurrentText(keep)

    def run_dynamics(self):
        self.refresh_dyn_sources()
        src = self.dyn_src.currentText()
        if not src:
            QMessageBox.information(self, "Photodynamics", "There is no fit result yet (an output folder with "
                                    "start.json and config_used.json). Run 'Prefit + ML' or an MCMC first.")
            return
        core = self._core("photodyn_dynamics.py")
        if not core:
            return
        args = [core, os.path.join(self._wd(), src), "--years", str(self.dyn_years.value()),
                "--nproc", str(self.nproc.value())]
        n = self.dyn_samples.value()
        if n:
            if not os.path.isfile(os.path.join(self._wd(), src, "chain.npy")):
                QMessageBox.information(self, "Photodynamics", f"Posterior samples need an MCMC folder with "
                                        f"chain.npy; {src} has none. Choose an *_mcmc folder or set the samples to 0.")
                return
            args += ["--samples", str(n)]
        self._start(args, f"long-term dynamics of {src}")

    def export_cloud(self):
        """Pack the MCMC run into a zip for the cloud (Kaggle): see photodyn_cloud.py."""
        import photodyn_cloud as C
        mode = self.current_mode()
        start, what = self.mcmc_start_file(mode)
        if start is None:
            QMessageBox.information(self, "Photodynamics", "MCMC: there is no fit result yet for this mode. Run "
                                    "'Prefit + ML' (or the perturber search) first, or give a start file.")
            return
        mc = dict(enabled=True, steps=self.mc_steps.value(), nwalkers=self.mc_walkers.value())
        cfg, core = self.write_config(quiet=True, mode=mode, start=start, mcmc=mc), self._core("photodyn2p.py")
        if not (cfg and core):
            return
        name = re.sub(r"[^A-Za-z0-9_-]+", "_", self.name.text().strip() or "system")
        out = os.path.join(self._wd(), "cloud", f"photodyn_{name}_{mode}_{time.strftime('%Y%m%d_%H%M')}.zip")
        try:
            rep = C.export_bundle(cfg, core, out, f"output_{mode}_mcmc", continue_chain=self.mc_continue.isChecked())
        except Exception as e:
            QMessageBox.warning(self, "Photodynamics", f"Could not make the cloud bundle:\n{e}")
            return
        self.log.appendPlainText(f"MCMC from {what}: {start}\n{rep}")
        QMessageBox.information(self, "Photodynamics", rep + "\n\nThe zip also holds README.txt with the steps on "
                                "Kaggle.")

    def import_cloud(self):
        import photodyn_cloud as C
        p, _ = QFileDialog.getOpenFileName(self, "Results of a cloud run", self._wd() or os.getcwd(),
                                           "Results (results_*.zip *.zip)", options=QFileDialog.DontUseNativeDialog)
        if not p:
            return
        try:
            rep = C.import_results(p, self._wd())
        except Exception as e:
            QMessageBox.warning(self, "Photodynamics", f"Could not import {p}:\n{e}")
            return
        self.log.appendPlainText(rep)
        self.list_files()

    def stop(self):
        """Stop the running computation with its sub-processes. First a stop file, which photodyn and the
        perturber search check (an MCMC then ends after the current step and analyses the chain; a prefit or
        ML fit ends at its next iteration), and on Linux/macOS also SIGTERM. Whatever still runs after 45 s is
        killed, on Windows with its whole process tree."""
        p = self.proc
        if p is None:
            return
        self.status.setText("stopping ...")
        try:
            open(self.stop_file, "w").write("stop\n")
        except (OSError, AttributeError):
            pass
        if sys.platform != "win32":
            p.terminate()
        QTimer.singleShot(45000, lambda: self._hard_kill(p) if self.proc is p else None)

    def _hard_kill(self, p):
        if sys.platform == "win32":
            import subprocess
            subprocess.run(["taskkill", "/PID", str(p.processId()), "/T", "/F"], capture_output=True)
        else:
            p.kill()

    def closeEvent(self, ev):
        if self.proc is not None:
            ans = QMessageBox.question(self, "Photodynamics", "A computation is running. Stop it and close?")
            if ans != QMessageBox.StandardButton.Yes:
                ev.ignore()
                return
            p = self.proc
            self.stop()
            if not p.waitForFinished(45000):
                self._hard_kill(p)
                p.waitForFinished(3000)
        self.save_state(quiet=True)
        super().closeEvent(ev)

    # ----------------------------------------------------------------------------------------- window state
    def get_state(self):
        rows = []
        for r in range(self.table.rowCount()):
            txt = lambda c: (self.table.item(r, c).text() if self.table.item(r, c) else "")  # noqa: E731
            rows.append(dict(name=txt(0), transiting=self.table.cellWidget(r, 1).isChecked(), P=txt(2), xml=txt(3),
                             unit=self.table.cellWidget(r, 4).currentText(), mlo=txt(5), mhi=txt(6), geo=txt(7),
                             search=self.table.cellWidget(r, 8).isChecked(), rp=txt(9)))
        return dict(version=1, name=self.name.text(), mstar=[self.mstar.value(), self.mstar_s.value()],
                    rstar=[self.rstar.value(), self.rstar_s.value()], planets=rows, mode=self.current_mode(),
                    lightcurves=[self.lc_list.item(i).text() for i in range(self.lc_list.count())],
                    gp=self.lc_gp.isChecked(), prot=[self.prot_lo.value(), self.prot_hi.value()],
                    gp_share=self.gp_share.currentData(), gp_fix_dq=self.gp_fix_dq.isChecked(),
                    dilution=self.dilution.currentText(), lc_window_h=self.lc_window.value(),
                    start=self.start.text(), start_seed=self.start_seed.isChecked(), rv=self.rv.text(),
                    rv_jitter=self.rv_jit.value(), floor=self.floor.value(), generations=self.gens.value(),
                    ml_iter=self.ml_iter.value(), ml_restarts=self.ml_restarts.value(),
                    processes=self.nproc.value(), search_mode=self.search_mode.currentData(), prior=self.prior,
                    mcmc=dict(walkers=self.mc_walkers.value(), steps=self.mc_steps.value(),
                              cont=self.mc_continue.isChecked()),
                    dynamics=dict(source=self.dyn_src.currentText(), years=self.dyn_years.value(),
                                  samples=self.dyn_samples.value()),
                    workdir=self._wd())

    def set_state(self, d):
        self.name.setText(d.get("name", "New system"))
        self.mstar.setValue(d["mstar"][0]); self.mstar_s.setValue(d["mstar"][1])
        self.rstar.setValue(d["rstar"][0]); self.rstar_s.setValue(d["rstar"][1])
        self.table.setRowCount(0)
        for p in d.get("planets", []):
            self.add_row(p["transiting"], p["name"], 0.0, p["xml"], p["unit"], p["mlo"], p["mhi"], p["geo"], p["rp"])
            r = self.table.rowCount() - 1
            self.table.item(r, 2).setText(p["P"])
            self.table.cellWidget(r, 8).setChecked(bool(p.get("search")) and not p["transiting"])
        i = self.mode.findData(d.get("mode", "ttv"))
        self.mode.setCurrentIndex(max(0, i))
        self.lc_list.clear()
        self.lc_list.addItems(d.get("lightcurves", []))
        self.lc_gp.setChecked(d.get("gp", True))
        self.gp_share.setCurrentIndex(max(0, self.gp_share.findData(d.get("gp_share", "segment"))))
        self.gp_fix_dq.setChecked(bool(d.get("gp_fix_dq", False)))
        self.prot_lo.setValue(d.get("prot", [1.0, 30.0])[0]); self.prot_hi.setValue(d.get("prot", [1.0, 30.0])[1])
        self.dilution.setCurrentText(d.get("dilution", "fixed"))
        self.lc_window.setValue(float(d.get("lc_window_h", 12.0)))
        self.start.setText(d.get("start", "")); self.rv.setText(d.get("rv", ""))
        self.start_seed.setChecked(bool(d.get("start_seed", False)))
        self.rv_jit.setValue(d.get("rv_jitter", 5.0)); self.floor.setValue(d.get("floor", 1.0))
        self.gens.setValue(d.get("generations", 200)); self.nproc.setValue(d.get("processes", self.nproc.value()))
        self.ml_iter.setValue(d.get("ml_iter", 400)); self.ml_restarts.setValue(d.get("ml_restarts", 3))
        i = self.search_mode.findData(d.get("search_mode", "thorough"))
        self.search_mode.setCurrentIndex(max(0, i))
        self.prior = dict(json.loads(json.dumps(DEFAULT_PRIOR)), **(d.get("prior") or {}))
        self._prior_summary()
        mc = d.get("mcmc") or {}
        self.mc_walkers.setValue(mc.get("walkers", 0)); self.mc_steps.setValue(mc.get("steps", 3000))
        self.mc_continue.setChecked(mc.get("cont", True))
        if d.get("workdir"):
            self.workdir.setText(d["workdir"])
        dy = d.get("dynamics") or {}
        self.dyn_years.setValue(int(dy.get("years", 10000))); self.dyn_samples.setValue(int(dy.get("samples", 0)))
        self.refresh_dyn_sources(keep=dy.get("source"))

    def save_state(self, path=None, quiet=False):
        wd = self._wd()
        if path is None:
            if not wd or self.table.rowCount() == 0:
                return None
            path = os.path.join(wd, STATE_FILE)
        try:
            os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
            with open(path, "w") as fh:
                json.dump(self.get_state(), fh, indent=1)
            self.settings.setValue("last_state", os.path.abspath(path))
        except OSError as e:
            if not quiet:
                QMessageBox.warning(self, "Photodynamics", f"Could not save the settings:\n{e}")
            return None
        return path

    def save_state_as(self):
        start = os.path.join(self._wd() or os.getcwd(), STATE_FILE)
        p, _ = QFileDialog.getSaveFileName(self, "Save the window settings", start, "Settings (*.json)",
                                           options=QFileDialog.DontUseNativeDialog)
        if p and self.save_state(p):
            self.log.appendPlainText(f"settings saved: {p}")

    def load_state_from(self):
        start = os.path.join(self._wd() or os.getcwd(), STATE_FILE)
        p, _ = QFileDialog.getOpenFileName(self, "Load window settings", start, "Settings (*.json);;All (*)",
                                           options=QFileDialog.DontUseNativeDialog)
        if not p:
            return
        try:
            d = json.load(open(p))
            if "planets" not in d or "mstar" not in d:
                raise ValueError("not a settings file of this window")
            self.set_state(d)
        except Exception as e:
            QMessageBox.warning(self, "Photodynamics", f"Could not load {p}:\n{e}")
            return
        self.settings.setValue("last_state", os.path.abspath(p))
        self.log.appendPlainText(f"settings loaded: {p}")

    def restore_last_state(self):
        """At start-up: fill the window with the settings of the last session (its photodyn_window.json)."""
        p = self.settings.value("last_state", "")
        if not p or not os.path.isfile(p):          # first start: the settings in the default work folder, if any
            p = os.path.join(self._default_workdir(), STATE_FILE)
            if not os.path.isfile(p):
                return
        try:
            d = json.load(open(p))
            if "planets" in d and "mstar" in d:
                self.set_state(d)
                self.log.appendPlainText(f"settings of the last session restored: {p}\n"
                                         "(Load settings... opens another system)")
        except Exception as e:
            self.log.appendPlainText(f"could not restore the last settings ({p}): {e}")

    def _logfile(self, txt):
        """Append the log of every run to photodyn_log.txt in the work folder, so it can be read back later."""
        try:
            wd = self._wd()
            if wd and os.path.isdir(wd):
                with open(os.path.join(wd, "photodyn_log.txt"), "a", encoding="utf-8") as fh:
                    fh.write(txt)
        except OSError:
            pass

    def _read(self):
        txt = bytes(self.proc.readAllStandardOutput()).decode("utf-8", "replace")
        self.log.moveCursor(self.log.textCursor().MoveOperation.End)
        self.log.insertPlainText(txt)
        self._logfile(txt)
        for line in txt.splitlines():
            if any(k in line for k in ("generation", "step ", "MCMC step", "prefit per candidate", "runs done",
                                       "geometry search for", "grid done", "full prefit", "maximum-likelihood fit",
                                       "restart ", "Integrating", "Checking the set-up", "  sample ")):
                self.status.setText("running: " + line.strip()[:90])

    def _done(self, code, _status):
        if self.proc is not None and self.proc.bytesAvailable():
            self._read()                    # the last lines (e.g. the message of a stopped search)
        self.log.appendPlainText(f"\n[process finished, code {code}]")
        try:
            os.remove(self.stop_file)
        except (OSError, AttributeError):
            pass
        self.status.setText("finished" if code == 0 else f"stopped / error (code {code})")
        self.proc = None
        for b in self.buttons:
            b.setEnabled(True)
        self.stop_btn.setEnabled(False)
        self.list_files()
        self.refresh_dyn_sources()
        if getattr(self, "run_label", "").startswith("perturber search"):    # show the summary figure at once
            items = self.files.findItems(os.path.join("perturber_search", "perturber_search.png"), Qt.MatchExactly)
            if items:
                self.files.setCurrentItem(items[0])
                self.log.appendPlainText("summary figure: perturber_search/perturber_search.png (double-click a "
                                         "file in the list to open it full size)")

    def list_files(self):
        self.files.clear()
        wd = self._wd()
        subs = ["output_ttv", "output_photodyn", "output_ttv_mcmc", "output_photodyn_mcmc", "output",
                "perturber_search", os.path.join("perturber_search", "ml")]
        subs += [os.path.join(f, "dynamics") for f in self.DYN_FOLDERS]
        for sub in subs:
            d = os.path.join(wd, sub)
            if os.path.isdir(d):
                for f in sorted(os.listdir(d)):
                    if f.endswith((".png", ".pdf", ".txt", ".md", ".json", ".csv")):
                        self.files.addItem(os.path.join(sub, f))

    def show_file(self, rel):
        if not rel:
            return
        p = os.path.join(self._wd(), rel)
        if p.endswith(".pdf"):                      # multi-page figures: open in the PDF viewer of the system
            open_local(p)
            self.log.appendPlainText(f"opened {rel} in the PDF viewer")
            return
        if p.endswith(".png"):
            pm = QPixmap(p)
            self.preview.setPixmap(pm.scaled(self.preview.size(), Qt.KeepAspectRatio, Qt.SmoothTransformation))
        else:
            try:
                txt = open(p, encoding="utf-8").read()
            except Exception as e:
                txt = str(e)
            if p.endswith(".json"):
                try:
                    txt = json.dumps(json.loads(txt), indent=1)[:6000]
                except Exception:
                    pass
            self.preview.clear()
            self.log.appendPlainText(f"\n===== {rel} =====\n{txt[:6000]}")


def default_photodyn_folder():
    """Where the photodyn scripts are when the user has not chosen a folder: next to the program in a frozen
    exoplanetpie (folder 'photodyn' beside the .exe), else next to this file; empty if not found."""
    import photodyn_launch
    bases = [os.path.dirname(sys.executable)] if photodyn_launch.frozen() else []
    bases.append(os.path.dirname(os.path.abspath(__file__)))
    for b in bases:
        for d in (os.path.join(b, "photodyn"), b):
            if os.path.isfile(os.path.join(d, "photodyn2p.py")):
                return d
    return ""


def open_local(path):
    """Open a local file (help page) in the browser; under WSL in the Windows browser (see open_help.py)."""
    try:
        from open_help import open_help           # exoplanetpie with fix_help_links.py applied
        return open_help(path)
    except ImportError:
        pass
    import platform
    import shutil
    import subprocess
    p = os.path.abspath(path)
    if os.environ.get("WSL_DISTRO_NAME") or "microsoft" in platform.uname().release.lower():
        try:
            win = subprocess.check_output(["wslpath", "-w", p], text=True).strip()
            subprocess.Popen([shutil.which("explorer.exe") or "/mnt/c/Windows/explorer.exe", win],
                             stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return True
        except (OSError, subprocess.CalledProcessError):
            pass
    return QDesktopServices.openUrl(QUrl.fromLocalFile(p))


def add_dashboard_step(dashboard, slot):
    """Add 'STEP 5: Photodynamical Modelling' to the exoplanetpie DashBoard, in the style of the other steps (a box
    with title and button on the left, a box with the explanation on the right), after STEP 4 (TTV) and before
    the Visualizer. Called from DashBoard.__init__; the Designer file ui_DashBoard.py is not changed."""
    if getattr(dashboard, "btn_PhotoDyn", None) is not None:
        return
    outer = QFrame(dashboard.scrollAreaWidgetContents)
    outer.setObjectName("frame_photodyn")
    outer.setMinimumSize(0, 125)
    outer.setMaximumSize(16777215, 125)
    outer.setFrameShape(QFrame.Shape.Box)
    outer.setFrameShadow(QFrame.Shadow.Raised)
    h = QHBoxLayout(outer)
    left = QFrame(outer)
    left.setMinimumSize(700, 0)
    left.setFrameShape(QFrame.Shape.Box)
    left.setFrameShadow(QFrame.Shadow.Raised)
    title = QLabel("STEP 5 : Photodynamical Modelling", left)
    title.setGeometry(QRect(20, 10, 420, 21))
    ref = getattr(dashboard, "label_9", None)            # the title font of STEP 4
    if ref is not None:
        title.setFont(ref.font())
    btn = QPushButton("Photodynamics (photodyn)", left)
    btn.setObjectName("btn_PhotoDyn")
    btn.setGeometry(QRect(30, 50, 241, 24))
    btn.clicked.connect(slot)
    helpbtn = QToolButton(left)                           # '?' like the other steps: opens help_PhotoDyn.html
    helpbtn.setObjectName("tool_help_photodyn")
    helpbtn.setText("?")
    helpbtn.setGeometry(QRect(360, 40, 31, 31))
    helpbtn.clicked.connect(lambda: open_local("./help_PhotoDyn.html"))
    right = QFrame(outer)
    right.setFrameShape(QFrame.Shape.Box)
    right.setFrameShadow(QFrame.Shadow.Raised)
    info = QLabel("<html><body><p>- Fit the mid-times and RVs of 2-8 interacting planets (N-body model).</p><p>- Find a non-transiting perturber from the TTVs of a transiting "
                  "planet.</p></body></html>", right)
    info.setGeometry(QRect(40, 10, 621, 71))
    info.setWordWrap(True)
    h.addWidget(left)
    h.addWidget(right)
    dashboard.btn_PhotoDyn = btn
    lay = dashboard.verticalLayout_3
    after = getattr(dashboard, "frame_17", None)          # the frame of STEP 4
    idx = lay.indexOf(after) if after is not None else -1
    if idx >= 0:
        lay.insertWidget(idx + 1, outer)
    else:
        lay.addWidget(outer)
