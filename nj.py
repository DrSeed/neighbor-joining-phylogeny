"""Neighbour-joining from a distance matrix, with the distance correction and
the bootstrap that make the tree mean something.

Three separate things get conflated as "building a tree":
  1. turning alignments into distances (and correcting them for multiple hits),
  2. turning distances into a topology,
  3. deciding which branches you believe.
This module does each one explicitly.
"""
import numpy as np

BASES = np.array(list("ACGT"))


def simulate_alignment(rng, tree, n_sites, root_seq=None):
    """Evolve sequences down a tree under Jukes-Cantor.

    `tree` is a nested structure: a leaf is a string name, an internal node is
    a list of (child, branch_length) pairs. Returns {name: sequence}.
    """
    if root_seq is None:
        root_seq = rng.integers(0, 4, size=n_sites)
    out = {}

    def walk(node, seq):
        if isinstance(node, str):
            out[node] = "".join(BASES[seq])
            return
        for child, length in node:
            walk(child, evolve(rng, seq, length))

    walk(tree, root_seq)
    return out


def evolve(rng, seq, t):
    """One branch of Jukes-Cantor evolution. Over time t each site changes to a
    different base with probability 3/4 (1 - exp(-4t/3))."""
    p_change = 0.75 * (1 - np.exp(-4 * t / 3))
    hit = rng.random(len(seq)) < p_change
    new = seq.copy()
    shift = rng.integers(1, 4, size=int(hit.sum()))
    new[hit] = (seq[hit] + shift) % 4
    return new


def p_distance(a, b):
    """Raw proportion of differing sites. Honest, and badly biased once
    sequences diverge: it cannot exceed 0.75 however long you wait."""
    x = np.frombuffer(a.encode(), dtype=np.uint8)
    y = np.frombuffer(b.encode(), dtype=np.uint8)
    return float((x != y).mean())


def jc69_distance(p):
    """Jukes-Cantor correction: expected substitutions per site, including the
    ones that happened and were overwritten. Undefined past p = 0.75."""
    if p >= 0.75:
        return np.nan
    return float(-0.75 * np.log(1 - 4 * p / 3))


def distance_matrix(seqs, names, correct=True):
    n = len(names)
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            p = p_distance(seqs[names[i]], seqs[names[j]])
            d = jc69_distance(p) if correct else p
            if np.isnan(d):          # saturated: cap rather than crash
                d = 3.0
            D[i, j] = D[j, i] = d
    return D


def neighbor_joining(D, names):
    """Saitou & Nei's algorithm. Returns (splits, nodes).

    splits: the bipartition of taxa induced by each internal edge, as frozensets
    nodes:  {node_id: (child_a, child_b, len_a, len_b)} for drawing
    """
    D = D.astype(float).copy()
    active = list(range(len(names)))
    members = {i: frozenset([names[i]]) for i in active}
    nodes, splits = {}, []
    next_id = len(names)
    taxa = frozenset(names)

    while len(active) > 2:
        n = len(active)
        idx = np.array(active)
        sub = D[np.ix_(idx, idx)]
        r = sub.sum(axis=1)
        # Q corrects raw distance for how far each taxon is from everything
        # else; without it, long branches attract each other.
        Q = (n - 2) * sub - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        flat = int(np.argmin(Q))
        a, b = divmod(flat, n)
        if a > b:
            a, b = b, a
        ia, ib = active[a], active[b]

        d_ab = D[ia, ib]
        la = 0.5 * d_ab + (r[a] - r[b]) / (2 * (n - 2))
        lb = d_ab - la
        new = next_id
        next_id += 1
        D = np.pad(D, ((0, 1), (0, 1)))
        for k in active:
            if k in (ia, ib):
                continue
            D[new, k] = D[k, new] = 0.5 * (D[ia, k] + D[ib, k] - d_ab)
        nodes[new] = (ia, ib, max(la, 0.0), max(lb, 0.0))
        members[new] = members[ia] | members[ib]
        if 1 < len(members[new]) < len(taxa) - 1:
            splits.append(canonical_split(members[new], taxa))
        active = [k for k in active if k not in (ia, ib)] + [new]

    ia, ib = active
    nodes[next_id] = (ia, ib, D[ia, ib] / 2, D[ia, ib] / 2)
    # Two joins can imply the same split (a 4-taxon tree has one internal edge,
    # not two), so dedupe in a fixed order.
    uniq = sorted(set(splits), key=lambda s: (len(s), sorted(s)))
    return uniq, nodes


def canonical_split(side, taxa):
    """An unrooted tree's edge splits the taxa in two; the split is the pair of
    sides, so store whichever side is smaller (ties broken alphabetically)."""
    other = taxa - side
    if len(side) < len(other) or (len(side) == len(other) and min(side) < min(other)):
        return side
    return other


def tree_splits(tree, taxa):
    """Internal-edge splits of a simulated tree, for comparison with the
    inferred one."""
    splits = []

    def walk(node):
        if isinstance(node, str):
            return frozenset([node])
        got = frozenset().union(*[walk(c) for c, _ in node])
        if 1 < len(got) < len(taxa) - 1:
            splits.append(canonical_split(got, taxa))
        return got

    walk(tree)
    return splits


def robinson_foulds(splits_a, splits_b):
    """Number of edges present in one tree and not the other. 0 = same
    topology."""
    a, b = set(splits_a), set(splits_b)
    return len(a - b) + len(b - a)


def bootstrap_support(seqs, names, n_boot, rng, correct=True):
    """Resample alignment columns with replacement, rebuild, and count how
    often each split of the original tree reappears."""
    length = len(next(iter(seqs.values())))
    arrays = {k: np.frombuffer(v.encode(), dtype=np.uint8) for k, v in seqs.items()}
    base_splits, _ = neighbor_joining(distance_matrix(seqs, names, correct), names)
    counts = {s: 0 for s in base_splits}
    for _ in range(n_boot):
        cols = rng.integers(0, length, size=length)
        resampled = {k: v[cols].tobytes().decode() for k, v in arrays.items()}
        got, _ = neighbor_joining(distance_matrix(resampled, names, correct), names)
        for s in set(got):
            if s in counts:
                counts[s] += 1
    return base_splits, {s: c / n_boot for s, c in counts.items()}
