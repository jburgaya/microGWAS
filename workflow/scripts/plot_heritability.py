#!/usr/bin/env python

"""
Plot heritability estimates across covariate adjustments.

For one target, shows h2 estimated with the genome-wide similarity matrix
("genetic variants") and with the lineage covariance ("lineages"), for:
naive model -> each covariate alone -> all covariates together.
The ALBI 95% CI is drawn on the naive estimates (the only ones ALBI covers).

Inputs are the per-covariate tables written by estimate_heritability.py
(--per-covariate-output) and, optionally, heritability_all.tsv for the CIs.
Also writes a summary table with the % reduction relative to the naive h2.
"""

from __future__ import annotations

import argparse
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLORS = {"genetic variants": "#0b4f4a", "lineages": "#98d9c2"}
PRETTY = {"none": "naïve", "all": "all covariates"}


def get_options():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("variants", help="heritability_per_covariate.tsv")
    parser.add_argument("lineages", help="heritability_lineages_per_covariate.tsv")
    parser.add_argument("--ci", default=None,
                        help="heritability_all.tsv (ALBI CIs for the naive estimates)")
    parser.add_argument("--output", nargs="+", default=["heritability_covariates.png"],
                        help="Output figure(s); format from extension (default: %(default)s)")
    parser.add_argument("--summary", default=None,
                        help="Write summary table (h2 and %% drop vs naive) to this file")
    parser.add_argument("--title", default=None, help="Plot title (e.g. the target name)")
    parser.add_argument("--dpi", type=int, default=300)
    return parser.parse_args()


def load_estimates(files):
    """Per-covariate h2 tables -> one long table (failed fits -> NaN)."""
    frames = []
    for genetics, path in files.items():
        d = pd.read_csv(path, sep="\t", dtype={"covariates": str, "label": str})
        d["genetics"] = genetics
        frames.append(d)
    df = pd.concat(frames, ignore_index=True)
    df["h2"] = pd.to_numeric(df["h2"], errors="coerce")
    return df


def load_naive_ci(path):
    """ALBI 95% CI for the naive estimates, indexed by genetics."""
    if path is None or not os.path.exists(path) or os.path.getsize(path) == 0:
        return None
    ci = pd.read_csv(path, sep="\t")
    ci = ci[ci["analysis"].astype(str).str.startswith("na")].copy()   # "naïve"
    ci["genetics"] = ci["genetics"].replace({"variants": "genetic variants"})
    ci = ci.set_index("genetics")[["h2_low", "h2_high"]].apply(pd.to_numeric, errors="coerce")
    return ci.dropna(how="any")


def analysis_order(df):
    """naive -> single covariates (config order) -> all covariates."""
    labels = list(dict.fromkeys(df["label"]))
    singles = [l for l in labels if l not in ("none", "all")]
    return ["none"] + singles + (["all"] if "all" in labels else [])


def to_wide(df):
    return (df.pivot(index="label", columns="genetics", values="h2")
              .reindex(analysis_order(df)))


def summarise(df):
    """h2 per analysis and % reduction relative to the naive estimate."""
    wide = to_wide(df)
    drop = wide.div(wide.loc["none"]).rsub(1).mul(100)
    return wide.round(4).join(drop.round(1).add_suffix(" (% drop)"))


def plot_heritability(df, ci=None, title=None, ax=None):
    """Grouped horizontal bar plot of h2 across covariate adjustments."""
    wide = to_wide(df)
    order = list(wide.index)
    groups = [g for g in COLORS if g in wide.columns]

    if ax is None:
        fig, ax = plt.subplots(figsize=(7, 0.55 * len(order) + 1.6))
    else:
        fig = ax.figure

    xmax = np.nanmax(wide.to_numpy(dtype=float))
    if ci is not None and len(ci):
        xmax = max(xmax, ci["h2_high"].max())
    xmax = xmax if np.isfinite(xmax) and xmax > 0 else 1.0
    pad = 0.012 * xmax
    y = np.arange(len(order))
    height = 0.8 / len(groups)

    for i, g in enumerate(groups):
        vals = wide[g].to_numpy(dtype=float)
        yy = y + (i - (len(groups) - 1) / 2) * height
        ax.barh(yy, np.nan_to_num(vals), height=height, color=COLORS[g], label=g)

        label_x = vals.copy()
        if ci is not None and g in ci.index and not np.isnan(vals[0]):
            lo, hi = ci.loc[g, ["h2_low", "h2_high"]]
            ax.errorbar(vals[0], yy[0],
                        xerr=[[max(vals[0] - lo, 0)], [max(hi - vals[0], 0)]],
                        fmt="none", ecolor="black", capsize=3, lw=1)
            label_x[0] = max(hi, vals[0])          # label past the CI

        for yv, v, x in zip(yy, vals, label_x):
            missing = np.isnan(v)
            ax.text((0 if missing else x) + pad, yv,
                    "n/a" if missing else "{:.3f}".format(v),
                    va="center", ha="left", fontsize=9)

    ax.set_yticks(y)
    ax.set_yticklabels([PRETTY.get(l, "+ " + l) for l in order])
    ax.invert_yaxis()
    ax.set_xlim(0, xmax * 1.15)
    ax.set_xlabel("heritability (h²)")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, loc="lower right")
    if title:
        ax.set_title(title, loc="left", fontweight="bold")
    fig.tight_layout()
    return fig, ax


def main():
    options = get_options()
    df = load_estimates({"genetic variants": options.variants,
                         "lineages": options.lineages})
    ci = load_naive_ci(options.ci)

    if options.summary:
        summarise(df).to_csv(options.summary, sep="\t")

    fig, _ = plot_heritability(df, ci, title=options.title)
    for out in options.output:
        fig.savefig(out, dpi=options.dpi, bbox_inches="tight")


if __name__ == "__main__":
    main()
