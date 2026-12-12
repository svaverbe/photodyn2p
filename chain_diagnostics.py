#!/usr/bin/env python
"""Diagnostics for a photodyn2p MCMC chain (emcee HDF5 back-end).

Usage:
    python chain_diagnostics.py [CHAIN_H5] [--burn N]

CHAIN_H5 defaults to output_ttv_mcmc/chain.h5 in the current folder.  Run it only when the MCMC is NOT
running: HDF5 does not allow reading a file that another process is writing.

Writes <chain folder>/chain_diagnostics.txt and chain_diagnostics.pdf:
  - acceptance per block of steps (the log shows the cumulative value)
  - per-walker acceptance and ln p: walkers that are stuck
  - autocorrelation time estimated at increasing chain lengths (does tau grow with N?)
  - first half versus second half of the chain after burn-in (shift in sigma)
  - trace plots of ln p and of every parameter
  - 2-D scatter plots of the most strongly correlated parameter pairs
"""
import argparse
import json
import os
import sys

import numpy as np

DEFAULT_WORKDIR = ""      # optional: a work folder to look in when no path is given


def find_chain(arg):
    if arg:
        p = os.path.abspath(arg)
        if os.path.isdir(p):
            p = os.path.join(p, "chain.h5")
        return p
    for base in [b for b in (os.getcwd(), DEFAULT_WORKDIR) if b]:
        p = os.path.join(base, "output_ttv_mcmc", "chain.h5")
        if os.path.isfile(p):
            return p
    return os.path.join(os.getcwd(), "output_ttv_mcmc", "chain.h5")


def tau_of(x):
    import logging
    import emcee
    logging.getLogger("emcee").setLevel(logging.ERROR)
    try:
        return emcee.autocorr.integrated_time(x, quiet=True)
    except Exception:
        return np.full(x.shape[2], np.nan)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("chain", nargs="?", help="chain.h5 (or the folder holding it)")
    ap.add_argument("--burn", type=int, default=None,
                    help="burn-in in steps (default: 3 x tau_max, at most half the chain)")
    a = ap.parse_args()

    import emcee
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    path = find_chain(a.chain)
    if not os.path.isfile(path):
        sys.exit(f"chain not found: {path}")
    try:
        be = emcee.backends.HDFBackend(path, read_only=True)
        chain = be.get_chain()              # (nsteps, nwalkers, ndim)
        lnp = be.get_log_prob()             # (nsteps, nwalkers)
    except (OSError, BlockingIOError) as e:
        sys.exit(f"cannot read {path} ({e}).\nIs the MCMC still running? Run this after it has finished.")
    nsteps, nw, nd = chain.shape
    try:
        with be.open() as f:
            T = int(f[be.name].attrs.get("thin_by", 1))     # photodyn2p stores every T-th step
    except Exception:
        T = 1
    npath = path + ".names.json"
    names = json.load(open(npath)) if os.path.isfile(npath) else [f"p{i}" for i in range(nd)]
    outdir = os.path.dirname(path)
    lines = []

    def say(s=""):
        print(s)
        lines.append(s)

    say(f"chain: {path}")
    say(f"{nsteps * T} steps x {nw} walkers x {nd} parameters"
        + (f" (every {T}th step stored: {nsteps} stored steps; the numbers below are in steps)" if T > 1 else ""))

    # --- acceptance per block (a walker 'accepts' when its position changes) -------
    moved = np.any(chain[1:] != chain[:-1], axis=2)          # (nsteps-1, nwalkers)
    block = max(100, nsteps // 15)
    say("")
    say(f"Acceptance per block of {block * T} steps (the log shows the cumulative value):"
        if T == 1 else f"Fraction of walkers that moved between stored steps ({T} steps apart; higher than the "
        f"acceptance per step), per block of {block * T} steps:")
    edges = list(range(0, nsteps - 1, block)) + [nsteps - 1]
    if len(edges) > 2 and edges[-1] - edges[-2] < block // 2:
        del edges[-2]                       # no tiny last block
    blk_x, blk_acc = [], []
    for s, e in zip(edges[:-1], edges[1:]):
        acc = moved[s:e].mean()
        blk_x.append(0.5 * (s + e) * T)
        blk_acc.append(acc)
        say(f"  steps {s * T + 1:6d}-{(e + 1) * T:6d}: {acc:.3f}")

    # --- walkers ------------------------------------------------------------------
    last = slice(max(0, nsteps - 1 - 2 * block), nsteps - 1)
    acc_w = moved[last].mean(axis=0)
    lnp_w = np.median(lnp[last.start:], axis=0)
    med_acc, med_lnp = np.median(acc_w), np.median(lnp_w)
    stuck = np.where((acc_w < 0.25 * med_acc) | (lnp_w < med_lnp - 10))[0]
    say("")
    say(f"Walkers over the last {(last.stop - last.start) * T} steps: {'acceptance' if T == 1 else 'moved'} median {med_acc:.3f} "
        f"(min {acc_w.min():.3f}, max {acc_w.max():.3f}); ln p median {med_lnp:.2f}")
    if len(stuck):
        say(f"  {len(stuck)} walker(s) stuck or far below the others (acceptance < 1/4 median "
            f"or ln p > 10 below the median):")
        for w in stuck[:20]:
            say(f"    walker {w:3d}: acceptance {acc_w[w]:.3f}  ln p {lnp_w[w]:.2f}")
    else:
        say("  no stuck walkers")

    # --- tau versus chain length ----------------------------------------------------
    say("")
    say("Autocorrelation time at increasing chain length (reliable only if N > 50 tau):")
    say("  if tau_max keeps growing in proportion to N, the chain has not yet explored")
    say("  the posterior and the true tau is longer than any of these estimates.")
    taus = []
    for frac in (0.25, 0.5, 0.75, 1.0):
        n = int(frac * nsteps)
        if n < 200:
            continue
        t = tau_of(chain[:n])
        taus.append((n, t))
        say(f"  N = {n * T:6d}: tau_max {np.nanmax(t) * T:7.0f} ({names[int(np.nanargmax(t))]}), "
            f"tau_median {np.nanmedian(t) * T:7.0f}, N/tau_max = {n / np.nanmax(t):5.1f}")
    tau = taus[-1][1] if taus else tau_of(chain)
    burn = int(a.burn / T) if a.burn is not None else int(min(3 * np.nanmax(tau), nsteps / 2))   # stored steps
    say("  slowest parameters: " + ", ".join(f"{names[i]} ({tau[i] * T:.0f})"
                                             for i in np.argsort(-np.nan_to_num(tau))[:6]))

    # --- first half versus second half ------------------------------------------------
    post = chain[burn:]
    h = len(post) // 2
    A, B = post[:h].reshape(-1, nd), post[h:].reshape(-1, nd)
    allp = post.reshape(-1, nd)
    sig = 0.5 * (np.percentile(allp, 84, axis=0) - np.percentile(allp, 16, axis=0))
    shift = (np.median(B, axis=0) - np.median(A, axis=0)) / np.where(sig > 0, sig, 1)
    wa = 0.5 * (np.percentile(A, 84, axis=0) - np.percentile(A, 16, axis=0))
    wb = 0.5 * (np.percentile(B, 84, axis=0) - np.percentile(B, 16, axis=0))
    wr = wb / np.where(wa > 0, wa, 1)
    say("")
    say(f"After burn-in ({burn * T} steps): second half against the first half")
    say("  shift = median difference in sigma (|shift| > 0.3: still drifting)")
    say("  width = ratio of the widths (outside 0.82-1.22: still spreading out or contracting)")
    for i in np.argsort(-np.maximum(np.abs(shift) / 0.3, np.abs(np.log(wr)) / 0.2)):
        flag = "  <--" if abs(shift[i]) > 0.3 or abs(np.log(wr[i])) > 0.2 else ""
        say(f"  {names[i]:16s} shift {shift[i]:+6.2f}  width {wr[i]:5.2f}   "
            f"median {np.median(allp[:, i]):.6g} +/- {sig[i]:.3g}{flag}")

    # --- correlations -------------------------------------------------------------------
    C = np.corrcoef(allp.T)
    pairs = sorted(((abs(C[i, j]), i, j) for i in range(nd) for j in range(i + 1, nd)
                    if np.isfinite(C[i, j])), reverse=True)
    wanted = [("cosi_d", "dOm_d"), ("cosi_c", "dOm_c"), ("b_b", "cosi_c"), ("P_d", "phi_d")]
    show = [(names.index(p), names.index(q)) for p, q in wanted if p in names and q in names]
    for _, i, j in pairs:
        if len(show) >= 9:
            break
        if (i, j) not in show:
            show.append((i, j))
    say("")
    say("Strongest correlations after burn-in:")
    for c, i, j in pairs[:10]:
        say(f"  {names[i]:16s} {names[j]:16s} r = {C[i, j]:+.3f}")

    # --- figures --------------------------------------------------------------------------
    pdf_path = os.path.join(outdir, "chain_diagnostics.pdf")
    steps = np.arange(1, nsteps + 1) * T
    with PdfPages(pdf_path) as pdf:
        fig, ax = plt.subplots(2, 1, figsize=(8.3, 8), constrained_layout=True)
        ax[0].plot(blk_x, blk_acc, "o-")
        ax[0].set_xlabel("step")
        ax[0].set_ylabel("acceptance in block")
        ax[0].set_ylim(0, None)
        ax[0].axvline(burn * T, color="0.5", ls="--", lw=0.8)
        ax[0].set_title("Acceptance per block of steps")
        lo = np.percentile(lnp, 5, axis=1)
        ax[1].fill_between(steps, lo, np.percentile(lnp, 95, axis=1), color="C0", alpha=0.3,
                           label="5-95 % of walkers")
        ax[1].plot(steps, np.median(lnp, axis=1), "C0", lw=1, label="median")
        ax[1].plot(steps, lnp.max(axis=1), "C2", lw=0.6, label="best walker")
        for w in stuck[:5]:
            ax[1].plot(steps, lnp[:, w], "C3", lw=0.5, alpha=0.7)
        top = np.nanmax(lnp)
        ax[1].set_ylim(max(np.nanmin(lo[nsteps // 10:]), top - 60) - 2, top + 2)
        ax[1].axvline(burn * T, color="0.5", ls="--", lw=0.8)
        ax[1].set_xlabel("step")
        ax[1].set_ylabel("ln p")
        ax[1].legend(fontsize=8)
        ax[1].set_title("ln p of the walkers" + (" (red: stuck walkers)" if len(stuck) else ""))
        pdf.savefig(fig)
        plt.close(fig)

        per = 8
        rng = np.random.default_rng(1)
        some = rng.choice(nw, size=min(6, nw), replace=False)
        for p0 in range(0, nd, per):
            idx = list(range(p0, min(nd, p0 + per)))
            fig, ax = plt.subplots(len(idx), 1, figsize=(8.3, 11.7), sharex=True,
                                   constrained_layout=True)
            ax = np.atleast_1d(ax)
            for k, i in enumerate(idx):
                x = chain[:, :, i]
                ax[k].fill_between(steps, np.percentile(x, 16, axis=1), np.percentile(x, 84, axis=1),
                                   color="C0", alpha=0.3)
                ax[k].plot(steps, np.median(x, axis=1), "C0", lw=0.8)
                for w in some:
                    ax[k].plot(steps, x[:, w], lw=0.3, alpha=0.6)
                ax[k].axvline(burn * T, color="0.5", ls="--", lw=0.8)
                ax[k].set_ylabel(names[i], fontsize=8)
                ax[k].tick_params(labelsize=7)
                ax[k].set_title(f"tau {tau[i] * T:.0f}   shift {shift[i]:+.2f} sigma", fontsize=7, loc="right")
            ax[-1].set_xlabel("step")
            fig.suptitle("Traces: median and 16-84 % of the walkers, plus 6 single walkers", fontsize=9)
            pdf.savefig(fig)
            plt.close(fig)

        thin = max(1, len(post) // 400)
        S = post[::thin].reshape(-1, nd)
        n = len(show)
        ncol = 3
        nrow = int(np.ceil(n / ncol))
        fig, ax = plt.subplots(nrow, ncol, figsize=(8.3, 2.8 * nrow + 0.5), constrained_layout=True)
        ax = np.atleast_1d(ax).ravel()
        for k, (i, j) in enumerate(show):
            ax[k].plot(S[:, i], S[:, j], ",", alpha=0.4)
            ax[k].set_xlabel(names[i], fontsize=8)
            ax[k].set_ylabel(names[j], fontsize=8)
            ax[k].tick_params(labelsize=7)
            ax[k].set_title(f"r = {C[i, j]:+.2f}", fontsize=8)
        for k in range(n, len(ax)):
            ax[k].axis("off")
        fig.suptitle("Samples after burn-in: chosen and most correlated pairs", fontsize=9)
        pdf.savefig(fig)
        plt.close(fig)

    txt = os.path.join(outdir, "chain_diagnostics.txt")
    with open(txt, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"\n-> {txt}\n-> {pdf_path}")


if __name__ == "__main__":
    main()
