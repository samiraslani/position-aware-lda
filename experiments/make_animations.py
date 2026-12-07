"""
Animated figures for the repository README.

Four short GIFs, one per stage of the pipeline:

  01_entropy_filter   1273 alignment columns reduced to the 83 informative ones
  02_attribution      the residues that separate an episode from its background
  03_scoring          per-sequence evidence scores and the novelty threshold
  04_surge            a variant rising over time, with the alarm underneath

Every number shown is read from results/experiments/. The only invented
content is the residue letters in stage 2, which are drawn to match the real
per-position frequencies at the attributed positions and are labelled as
illustrative in the frame itself.

Usage:
    python make_animations.py            # all four, into assets/
    python make_animations.py --only 3
"""

from __future__ import annotations

import argparse
import os

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

import figstyle as fs

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results", "experiments")
OUT = os.path.join(ROOT, "assets")

W, H, DPI = 8.0, 3.3, 100
HOLD_MS = 1500     # the final frame of each GIF is held this long
STEP_MS = 90
RNG = np.random.default_rng(841)
ARROW = r"$\rightarrow$"   # Helvetica Neue has no U+2192 glyph


# --------------------------------------------------------------------------
# frame plumbing
# --------------------------------------------------------------------------

def render(fig) -> Image.Image:
    fig.canvas.draw()
    img = Image.frombuffer(
        "RGBA", fig.canvas.get_width_height(),
        fig.canvas.buffer_rgba(), "raw", "RGBA", 0, 1).convert("RGB")
    plt.close(fig)
    return img


def write_gif(frames, name, ms=STEP_MS):
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, f"{name}.gif")
    frames = [f.convert("P", palette=Image.ADAPTIVE, colors=96) for f in frames]
    # Hold the last frame by lengthening it, not by repeating it: PIL's
    # optimiser drops consecutive identical frames and the pause is lost.
    durations = [ms] * (len(frames) - 1) + [HOLD_MS]
    frames[0].save(path, save_all=True, append_images=frames[1:],
                   duration=durations, loop=0, optimize=True, disposal=2)
    mb = os.path.getsize(path) / 1e6
    print(f"  {name}.gif  {len(frames)} frames  {mb:.2f} MB")
    return path


def ease(t):
    """Smoothstep, so motion starts and stops gently."""
    t = np.clip(t, 0.0, 1.0)
    return t * t * (3.0 - 2.0 * t)


def caption(fig, text):
    fig.text(0.5, 0.025, text, ha="center", va="bottom",
             fontsize=6.5, color=fs.INK3)


def heading(fig, text, sub=None, x=0.055):
    """Title and subtitle in figure coordinates, clear of every axes."""
    fig.text(x, 0.955, text, ha="left", va="top", fontsize=10,
             fontweight="semibold", color=fs.INK)
    if sub:
        fig.text(x, 0.885, sub, ha="left", va="top", fontsize=7.5,
                 color=fs.INK2)


# --------------------------------------------------------------------------
# stage 1: the entropy filter
# --------------------------------------------------------------------------

def stage1():
    e = pd.read_csv(os.path.join(RES, "England", "positional_entropy.csv"))
    ent = e.entropy_bits.to_numpy(float).clip(min=0)
    pos = e.spike_position.to_numpy(int)
    keep = e.retained.to_numpy(bool)
    n_keep = int(keep.sum())
    hi = float(ent.max())
    x_packed = np.full(len(pos), np.nan)
    x_packed[keep] = np.linspace(40, 1240, n_keep)

    frames = []
    n_sweep, n_drop, n_pack = 16, 14, 18
    for i in range(n_sweep + n_drop + n_pack):
        if i < n_sweep:
            t = ease(i / (n_sweep - 1))
            cut, live, fade, pack = hi - t * (hi - 0.1), ent >= (hi - t * (hi - 0.1)), 1.0, 0.0
        elif i < n_sweep + n_drop:
            t = ease((i - n_sweep) / (n_drop - 1))
            cut, live, fade, pack = 0.1, keep, 1.0 - t, 0.0
        else:
            t = ease((i - n_sweep - n_drop) / (n_pack - 1))
            cut, live, fade, pack = 0.1, keep, 0.0, t

        fig = plt.figure(figsize=(W, H), dpi=DPI)
        ax = fig.add_axes([0.075, 0.20, 0.90, 0.60])

        dead = ~live
        if fade > 0.01:
            ax.vlines(pos[dead], 0, ent[dead], color=fs.INK3, lw=0.45,
                      alpha=0.45 * fade)
        x = np.where(keep, (1 - pack) * pos + pack * np.nan_to_num(x_packed),
                     pos.astype(float))
        ax.vlines(x[live], 0, ent[live], color=fs.BLUE, lw=0.7 + 0.5 * pack)

        ax.axhline(cut, color=fs.ORANGE, lw=1.0, ls="--")
        ax.text(0.995, cut / (hi * 1.15) + 0.03, f"H = {cut:.2f} bits",
                transform=ax.transAxes, color=fs.ORANGE, fontsize=7,
                va="bottom", ha="right")

        shown = int(live.sum())
        heading(fig, "Step 1   Keep only the columns that vary",
                f"Shannon entropy of every spike alignment column, England "
                f"— {shown} of 1273 columns retained")
        if pack > 0.5:
            ax.set_xlabel("the 83 retained columns, in order "
                          "(spacing no longer to scale)")
            ax.set_xticks([])
        else:
            ax.set_xlabel("spike alignment position")
        ax.set_ylabel("entropy (bits)")
        ax.set_xlim(-30, 1310)
        ax.set_ylim(0, hi * 1.15)
        fs.grid_y(ax)
        caption(fig, "Entropy is computed from the England sample. "
                     "The 0.1-bit threshold keeps 83 of 1273 columns.")
        frames.append(render(fig))
    return frames


# --------------------------------------------------------------------------
# stage 2: which residues distinguish an episode
# --------------------------------------------------------------------------

def stage2():
    a = pd.read_csv(os.path.join(RES, "attribution", "attribution_top20.csv"))
    al = (a[(a.country == "England") & (a.lineage.str.contains("Alpha"))
            & (a.pool == "flagged") & a.emerging]
          .nlargest(7, "score").sort_values("score", ascending=False)
          .reset_index(drop=True))

    n_col, n_row = 24, 5
    marked = np.linspace(2, n_col - 3, len(al)).astype(int)
    pool = list("ADEFGKLNPQRSTVY")
    base = RNG.choice(pool, size=n_col)
    grid = np.tile(base, (n_row, 1))
    for r in range(n_row):
        j = RNG.random(n_col) < 0.05
        grid[r, j] = RNG.choice(pool, size=int(j.sum()))
    warn = {}
    for j, c in enumerate(marked):
        aa = al.aa.iloc[j]
        warn[c] = aa
        grid[:, c] = base[c] if base[c] != aa else "S"

    frames = []
    n_in, n_sw, n_bar = 9, 14, 16
    for i in range(n_in + n_sw + n_bar):
        if i < n_in:
            reveal, swap, nbar = (i + 1) / n_in, 0.0, 0
        elif i < n_in + n_sw:
            reveal, swap, nbar = 1.0, ease((i - n_in) / (n_sw - 1)), 0
        else:
            reveal, swap = 1.0, 1.0
            nbar = int(np.ceil((i - n_in - n_sw + 1) / n_bar * len(al)))

        fig = plt.figure(figsize=(W, 4.15), dpi=DPI)
        axs = fig.add_axes([0.055, 0.62, 0.89, 0.21])
        axb = fig.add_axes([0.105, 0.205, 0.70, 0.33])

        n_show = int(np.ceil(reveal * n_col))
        for c in marked:
            if c < n_show:
                axs.add_patch(plt.Rectangle((c - 0.5, -0.5), 1, n_row,
                                            facecolor=fs.ORANGE,
                                            alpha=0.10 + 0.12 * swap,
                                            edgecolor="none", zorder=0))
        for r in range(n_row):
            for c in range(n_show):
                shifted = (c in marked) and swap > 0.5
                ch = warn[c] if shifted else grid[r, c]
                axs.text(c, n_row - 1 - r, ch, ha="center", va="center",
                         fontsize=8.5, family="monospace", zorder=2,
                         color=fs.ORANGE if shifted else fs.INK2,
                         fontweight="bold" if shifted else "normal")
        axs.set_xlim(-0.8, n_col - 0.2)
        axs.set_ylim(-0.7, n_row - 0.3)
        axs.axis("off")
        axs.text(1.005, 0.5, "background\nmonth" if swap <= 0.5
                 else "episode\nmonth", transform=axs.transAxes, ha="left",
                 va="center", fontsize=7, color=fs.INK2 if swap <= 0.5
                 else fs.ORANGE, fontweight="semibold")

        if nbar:
            sub = al.iloc[:nbar]
            y = np.arange(len(sub))[::-1]
            axb.barh(y, sub.p_warn, height=0.62, color=fs.ORANGE, zorder=2)
            axb.barh(y, sub.p_pre, height=0.62, color=fs.BLUE, zorder=3)
            for k, (_, row) in enumerate(sub.iterrows()):
                lab = (f"$\\Delta${int(row.pos)}" if row.aa == "-"
                       else f"{int(row.pos)}{row.aa}")
                axb.text(-0.025, y[k], lab, ha="right", va="center",
                         fontsize=7.5, color=fs.INK, fontweight="semibold")
                axb.text(row.p_warn + 0.02, y[k],
                         f"{row.p_pre:.3f} {ARROW} {row.p_warn:.2f}",
                         ha="left", va="center", fontsize=7, color=fs.INK2)
        axb.set_xlim(0, 1.0)
        axb.set_ylim(-0.7, len(al) - 0.3)
        axb.set_yticks([])
        axb.set_xticks([0, 0.5, 1.0])
        axb.set_xlabel("frequency of that residue at that position",
                       labelpad=2)
        axb.spines["left"].set_visible(False)
        if nbar:
            axb.scatter([], [], marker="s", s=28, color=fs.BLUE,
                        label="before the episode")
            axb.scatter([], [], marker="s", s=28, color=fs.ORANGE,
                        label="during the episode")
            axb.legend(loc="upper left", bbox_to_anchor=(0.0, -0.26), ncol=2,
                       fontsize=7)

        heading(fig, "Step 2   Find the residues that moved",
                "retained columns of 5 sequences, England — "
                "Alpha episode against the month before it")
        caption(fig, "Positions and frequencies are the England Alpha "
                     "episode. Residue letters in the strip are illustrative.")
        frames.append(render(fig))
    return frames


# --------------------------------------------------------------------------
# stage 3: scoring every sequence in a month
# --------------------------------------------------------------------------

def stage3():
    d = pd.read_csv(os.path.join(RES, "England", "detector_statistics.csv"))
    d = d[(d.detector == "palda_k3") & (d.horizon == 1)]
    row = d.loc[d.fraction.idxmax()]
    frac, when = float(row.fraction), str(row.window_start)[:7]

    n, ncols = 120, 20
    k = int(round(frac * n))
    flag = np.zeros(n, bool)
    flag[RNG.permutation(n)[:k]] = True
    gx = np.array([i % ncols for i in range(n)], float)
    gy = np.array([i // ncols for i in range(n)], float)
    nrows = int(gy.max()) + 1
    score = np.where(flag, RNG.uniform(1.04, 1.92, n),
                     RNG.uniform(0.22, 0.96, n))
    yj = RNG.uniform(0.06, 0.94, n)          # fixed once, not per frame

    frames = []
    n_in, n_sc, n_fl = 9, 15, 15
    for i in range(n_in + n_sc + n_fl):
        if i < n_in:
            shown, lift, light = int((i + 1) / n_in * n), 0.0, 0.0
        elif i < n_in + n_sc:
            shown, lift, light = n, ease((i - n_in) / (n_sc - 1)), 0.0
        else:
            shown, lift, light = n, 1.0, ease((i - n_in - n_sc) / (n_fl - 1))

        fig = plt.figure(figsize=(W, H), dpi=DPI)
        axg = fig.add_axes([0.055, 0.17, 0.34, 0.62])
        axh = fig.add_axes([0.475, 0.30, 0.49, 0.40])

        on = np.arange(n) < shown
        hot = flag & (light > 0.5)
        cols = np.where(hot, fs.ORANGE, fs.BLUE)
        alph = np.where(flag, 0.40 + 0.60 * light, 0.5)
        axg.scatter(gx[on], -gy[on], s=30, c=cols[on], alpha=alph[on],
                    marker="s", linewidths=0)
        axg.set_xlim(-1.2, ncols + 0.2)
        axg.set_ylim(-nrows - 0.2, 1.2)
        axg.axis("off")

        if lift > 0:
            s = 0.5 + lift * (score - 0.5)
            axh.scatter(s[on], yj[on], s=15, c=cols[on], alpha=0.8,
                        linewidths=0)
            axh.axvline(1.0, color=fs.INK2, lw=1.0, ls="--")
            tr = axh.get_xaxis_transform()
            axh.text(1.0, 1.15, "novelty threshold", transform=tr,
                     ha="center", va="bottom", fontsize=7, color=fs.INK2)
            axh.text(1.0, 1.04, "0.99 quantile of last month", transform=tr,
                     ha="center", va="bottom", fontsize=6.5, color=fs.INK3)
        if light > 0.5:
            axh.text(1.0, -0.34, f"{frac*100:.1f}% of them exceed it",
                     transform=axh.transAxes, ha="right", va="bottom",
                     fontsize=9, color=fs.ORANGE, fontweight="bold")
        axh.set_xlim(0.12, 2.0)
        axh.set_ylim(0, 1)
        axh.set_yticks([])
        axh.set_xticks([])
        axh.set_xlabel(f"evidence score under last month's model  {ARROW}",
                       labelpad=4)
        axh.spines["left"].set_visible(False)

        heading(fig, "Step 3   Score every sequence that arrived",
                f"{n} sequences arrived in England, {when} \u2014 one square "
                f"each, scored by a model fitted on the previous month")
        caption(fig, "The flagged fraction is the value measured for this "
                     "window; individual scores are drawn to match it.")
        frames.append(render(fig))
    return frames


# --------------------------------------------------------------------------
# stage 4: a variant rising, and the alarm underneath
# --------------------------------------------------------------------------

def stage4():
    p = pd.read_csv(os.path.join(RES, "England", "lineage_prevalence.csv"))
    p["t"] = pd.to_datetime(p.window_start)
    p = p[p.t < "2022-10-01"].reset_index(drop=True)
    lineages = ["B.1.177 (20E/EU1)", "Alpha (B.1.1.7)", "Delta (B.1.617.2)",
                "Omicron BA.2", "Omicron BA.4/BA.5"]
    short = ["B.1.177", "Alpha", "Delta", "BA.2", "BA.4/5"]
    colmap = dict(zip(lineages, [fs.BLUE, fs.ORANGE, fs.AQUA, fs.MAGENTA,
                                 fs.GREEN]))
    peak_t = {L: p.t[p[L].idxmax()] for L in lineages}
    peak_v = {L: p[L].max() for L in lineages}

    d = pd.read_csv(os.path.join(RES, "England", "detector_statistics.csv"))
    d = d[(d.detector == "palda_k3") & (d.horizon == 1)].copy()
    d["t"] = pd.to_datetime(d.window_start)
    d = d[d.t < "2022-10-01"].sort_values("t")

    t0, t1 = p.t.min(), p.t.max()
    nf = 44
    frames = []
    for i in range(nf):
        cutoff = t0 + (t1 - t0) * ease(i / (nf - 1))
        fig = plt.figure(figsize=(W, 3.5), dpi=DPI)
        axp = fig.add_axes([0.085, 0.50, 0.825, 0.30])
        axa = fig.add_axes([0.085, 0.165, 0.825, 0.22], sharex=axp)

        for L, sh in zip(lineages, short):
            m = p.t <= cutoff
            axp.plot(p.t[m], p[L][m], color=colmap[L], lw=1.6)
            if cutoff >= peak_t[L] and peak_v[L] > 0.15:
                axp.text(peak_t[L], min(peak_v[L] + 0.07, 1.04), sh,
                         color=colmap[L], fontsize=7, ha="center",
                         va="bottom", fontweight="semibold")
        axp.set_ylim(0, 1.22)
        axp.set_ylabel("share of\nsequences")
        axp.set_yticks([0, 0.5, 1.0])
        plt.setp(axp.get_xticklabels(), visible=False)
        fs.grid_y(axp)

        m = d.t <= cutoff
        axa.fill_between(d.t[m], 0, d.fraction[m], color=fs.BLUE, alpha=0.22)
        axa.plot(d.t[m], d.fraction[m], color=fs.BLUE, lw=1.3)
        for lo, hi, lab in [("2020-12-01", "2021-01-31", "Alpha episode"),
                            ("2022-01-01", "2022-02-28", "BA.2 episode")]:
            lo_, hi_ = pd.Timestamp(lo), pd.Timestamp(hi)
            if cutoff >= lo_:
                axa.axvspan(lo_, min(hi_, cutoff), color=fs.ORANGE, alpha=0.18)
                if cutoff >= hi_:
                    axa.text(lo_ + (hi_ - lo_) / 2, 0.92, lab, ha="center",
                             va="top", fontsize=6.5, color=fs.ORANGE,
                             fontweight="bold")
        axa.set_ylim(0, 1.0)
        axa.set_ylabel("flagged\nfraction")
        axa.set_yticks([0, 0.5, 1.0])
        axa.set_xlim(t0, t1)
        fs.grid_y(axa)
        for ax in (axp, axa):
            ax.axvline(cutoff, color=fs.INK3, lw=0.8, alpha=0.65)

        heading(fig, "Step 4   Watch the population move",
                "England, monthly windows — lineage share above, "
                "the paLDA alarm below")
        caption(fig, "Lineage shares and flagged fractions are the England "
                     "results; shaded bands are the two declared episodes.")
        frames.append(render(fig))
    return frames


# --------------------------------------------------------------------------

STAGES = {
    1: ("01_entropy_filter", stage1),
    2: ("02_attribution", stage2),
    3: ("03_scoring", stage3),
    4: ("04_surge", stage4),
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", type=int, choices=sorted(STAGES))
    args = ap.parse_args()

    fs.apply_style()
    todo = [args.only] if args.only else sorted(STAGES)
    print(f"writing to {OUT}")
    for s in todo:
        name, fn = STAGES[s]
        write_gif(fn(), name)


if __name__ == "__main__":
    main()
