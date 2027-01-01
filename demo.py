"""Build neighbour-joining trees from simulated alignments and measure what
the distance correction is worth. Writes figures/demo.png and
results/summary.csv."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from nj import (simulate_alignment, evolve, p_distance, jc69_distance,
                distance_matrix, neighbor_joining, tree_splits,
                robinson_foulds, bootstrap_support, BASES)

SEED = 42
NAMES = ["A", "B", "C", "D", "E", "F", "G", "H"]
LENGTHS = [100, 200, 500, 1000, 2000]
N_REPS = 20
N_BOOT = 100

# Two very long branches (A and G) sit in different clades. That is the setup
# that breaks uncorrected distances.
CLADE1 = [([("A", 0.50), ("B", 0.03)], 0.06), ([("C", 0.03), ("D", 0.03)], 0.06)]
CLADE2 = [([("E", 0.03), ("F", 0.03)], 0.06), ([("G", 0.50), ("H", 0.03)], 0.06)]
TREE = [(CLADE1, 0.05), (CLADE2, 0.05)]
TRUE_SPLITS = tree_splits(TREE, frozenset(NAMES))


def draw_tree(ax, nodes, support, title):
    """Simple rectangular cladogram. x is distance from the root join, y is
    leaf order."""
    root = max(nodes)
    counter = [0]

    def layout(node, x):
        if node not in nodes:                      # a leaf
            y = counter[0]
            counter[0] += 1
            ax.text(x + 0.01, y, NAMES[node], va="center", fontsize=10)
            return y
        a, b, la, lb = nodes[node]
        ya = layout(a, x + la)
        yb = layout(b, x + lb)
        ax.plot([x, x + la], [ya, ya], "k-", lw=1.2)
        ax.plot([x, x + lb], [yb, yb], "k-", lw=1.2)
        ax.plot([x, x], [ya, yb], "k-", lw=1.2)
        y = (ya + yb) / 2
        if node in support:
            ax.text(x, y, f"{support[node]*100:.0f}", fontsize=8,
                    color="#C44E52", ha="right", va="bottom")
        return y

    layout(root, 0.0)
    ax.set_yticks([])
    ax.set_xlabel("Substitutions per site")
    ax.set_title(title)
    ax.spines[["top", "right", "left"]].set_visible(False)


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(SEED)

    # --- Panel 1: one tree, with bootstrap support -----------------------
    seqs = simulate_alignment(rng, TREE, 1000)
    splits, nodes = neighbor_joining(distance_matrix(seqs, NAMES, True), NAMES)
    _, support_by_split = bootstrap_support(seqs, NAMES, N_BOOT, rng, True)
    # Map each internal node of the drawn tree to its split's support.
    members = {i: frozenset([n]) for i, n in enumerate(NAMES)}
    taxa = frozenset(NAMES)
    support = {}
    for node in sorted(nodes):
        a, b, _, _ = nodes[node]
        members[node] = members[a] | members[b]
        side = members[node]
        other = taxa - side
        key = side if (len(side) < len(other) or
                       (len(side) == len(other) and min(side) < min(other))) else other
        if key in support_by_split:
            support[node] = support_by_split[key]
    rf_shown = robinson_foulds(splits, TRUE_SPLITS)

    # The same alignment, analysed with raw p-distances, and how strongly the
    # bootstrap backs whatever it produces.
    p_splits, _ = neighbor_joining(distance_matrix(seqs, NAMES, False), NAMES)
    _, p_support = bootstrap_support(seqs, NAMES, N_BOOT, rng, False)
    rf_p = robinson_foulds(p_splits, TRUE_SPLITS)
    wrong = [s for s in p_splits if s not in set(TRUE_SPLITS)]

    # --- Panel 2: saturation ---------------------------------------------
    sat_rows = []
    base = rng.integers(0, 4, size=5000)
    for t in np.linspace(0.02, 1.5, 24):
        a = "".join(BASES[evolve(rng, base, t / 2)])
        b = "".join(BASES[evolve(rng, base, t / 2)])
        p = p_distance(a, b)
        sat_rows.append(dict(true_distance=t, p_distance=p,
                             jc_distance=jc69_distance(p)))
    sat = pd.DataFrame(sat_rows)

    # --- Panel 3: topology accuracy vs alignment length -------------------
    rows = []
    for length in LENGTHS:
        for rep in range(N_REPS):
            s = simulate_alignment(rng, TREE, length)
            for label, correct in (("p-distance", False), ("JC69", True)):
                got, _ = neighbor_joining(distance_matrix(s, NAMES, correct), NAMES)
                rows.append(dict(alignment_length=length, rep=rep, distance=label,
                                 rf=robinson_foulds(got, TRUE_SPLITS)))
    df = pd.DataFrame(rows)
    acc = (df.groupby(["distance", "alignment_length"], as_index=False)
             .agg(mean_rf=("rf", "mean"), prop_exact=("rf", lambda v: (v == 0).mean()))
             .sort_values(["distance", "alignment_length"]))
    acc.to_csv("results/summary.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

    draw_tree(axes[0], nodes, support,
              f"JC69 tree, 1000 bp (RF to truth = {rf_shown})\nred = bootstrap support (%)")

    ax = axes[1]
    ax.plot(sat.true_distance, sat.p_distance, "o-", ms=4, label="p-distance (raw)")
    ax.plot(sat.true_distance, sat.jc_distance, "s-", ms=4, label="JC69-corrected")
    ax.plot([0, 1.5], [0, 1.5], "k--", lw=1, label="truth")
    ax.axhline(0.75, color="grey", ls=":", lw=1)
    ax.text(0.05, 0.77, "p-distance ceiling = 0.75", fontsize=8, color="grey")
    ax.set_xlabel("True substitutions per site")
    ax.set_ylabel("Estimated distance")
    ax.set_title("Raw distances saturate")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[2]
    for label, style in (("p-distance", "o-"), ("JC69", "s-")):
        sub = acc[acc.distance == label]
        ax.plot(sub.alignment_length, sub.prop_exact * 100, style, label=label)
    ax.set_xscale("log")
    ax.set_xlabel("Alignment length (bp)")
    ax.set_ylabel("Runs recovering the true topology (%)")
    ax.set_title(f"Topology accuracy ({N_REPS} runs each)")
    ax.set_ylim(-5, 105)
    ax.legend()
    ax.grid(alpha=0.3)

    fig.suptitle("Neighbour-joining: the correction matters more than the algorithm",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=130)

    print(acc.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(f"\nJC69 tree on the same 1000 bp: RF to truth = {rf_shown}")
    print(f"p-distance tree on the same 1000 bp: RF to truth = {rf_p}")
    for sp in sorted(wrong, key=lambda s: sorted(s)):
        print(f"  wrong split {{{','.join(sorted(sp))}}} has "
              f"{p_support[sp]*100:.0f}% bootstrap support")
    print("bootstrap support:",
          {",".join(sorted(k)): round(v, 2) for k, v in
           sorted(support_by_split.items(), key=lambda kv: sorted(kv[0]))})
    print("\nsaturation at true d=1.5: p =",
          round(float(sat.p_distance.iloc[-1]), 3), " JC =",
          round(float(sat.jc_distance.iloc[-1]), 3))


if __name__ == "__main__":
    main()
