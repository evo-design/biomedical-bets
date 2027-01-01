"""Phylogenetic utilities: parse the Upham NEXUS tree, Brownian covariance of tips, and PGLS with Pagel's lambda."""
import re

import numpy as np
from scipy import stats
from scipy.optimize import minimize_scalar

from common import TREE, need


def load_tree(path=TREE):
    txt = open(need(path)).read()
    tr = {}
    m = re.search(r"Translate(.*?);", txt, flags=re.S | re.I)
    for line in m.group(1).strip().split("\n"):
        line = line.strip().rstrip(",")
        if not line:
            continue
        k, v = line.split(None, 1)
        tr[k] = v.strip().strip("'")
    t = re.search(r"tree\s+\S+\s*=\s*(?:\[&R\])?\s*(.*?;)", txt, flags=re.S | re.I).group(1)
    t = re.sub(r"\[[^\]]*\]", "", t)
    nodes = [[-1, 0.0, None]]  # node 0 is a wrapper whose first child is the real root
    cur, i, n = 0, 0, len(t)
    while i < n:
        c = t[i]
        if c == "(":
            nodes.append([cur, 0.0, None])
            cur = len(nodes) - 1
            i += 1
        elif c == ",":
            cur = nodes[cur][0]
            nodes.append([cur, 0.0, None])
            cur = len(nodes) - 1
            i += 1
        elif c == ")":
            cur = nodes[cur][0]
            i += 1
        elif c == ":":
            j = i + 1
            while j < n and t[j] not in ",();":
                j += 1
            nodes[cur][1] = float(t[i + 1:j])
            i = j
        elif c == ";":
            break
        else:
            j = i
            while j < n and t[j] not in ":,();":
                j += 1
            nodes[cur][2] = t[i:j].strip()
            i = j
    parent = np.array([x[0] for x in nodes])
    blen = np.array([x[1] for x in nodes])
    names = {idx: tr.get(x[2], x[2]) for idx, x in enumerate(nodes) if x[2]}
    depth = np.zeros(len(nodes))
    for idx in range(1, len(nodes)):
        depth[idx] = depth[parent[idx]] + blen[idx]
    return parent, depth, names


def tip_index(names):
    """'genus species' (lower case) -> node index; tip labels look like Genus_species_FAMILY_ORDER."""
    d = {}
    for idx, nm in names.items():
        parts = nm.split("_")
        if len(parts) >= 2:
            d[(parts[0] + " " + parts[1]).lower()] = idx
    return d


def ancestors(idx, parent):
    out = []
    while idx != -1:
        out.append(idx)
        idx = parent[idx]
    return out


def vcv(tips, parent, depth):
    anc = [set(ancestors(t, parent)) for t in tips]
    ancl = [ancestors(t, parent) for t in tips]
    k = len(tips)
    V = np.zeros((k, k))
    for a in range(k):
        V[a, a] = depth[tips[a]]
        for b in range(a + 1, k):
            for x in ancl[b]:
                if x in anc[a]:
                    V[a, b] = V[b, a] = depth[x]
                    break
    return V


def gls(y, X, V):
    L = np.linalg.cholesky(V)
    Li = np.linalg.inv(L)
    ys, Xs = Li @ y, Li @ X
    beta = np.linalg.lstsq(Xs, ys, rcond=None)[0]
    r = ys - Xs @ beta
    n, p = X.shape
    s2 = (r @ r) / (n - p)
    se = np.sqrt(np.diag(s2 * np.linalg.inv(Xs.T @ Xs)))
    t = beta / se
    pv = 2 * stats.t.sf(np.abs(t), n - p)
    s2ml = (r @ r) / n
    ll = -0.5 * (n * np.log(2 * np.pi * s2ml) + 2 * np.sum(np.log(np.diag(L))) + n)
    return beta, se, t, pv, ll


def pgls(y, X, V, lam=None):
    """GLS with Pagel's lambda; lambda by maximum likelihood on [0, 1] unless given (1 = Brownian motion)."""
    D = np.diag(np.diag(V))
    if lam is None:
        o = minimize_scalar(lambda lv: -gls(y, X, lv * (V - D) + D)[4], bounds=(0, 1), method="bounded")
        lam = float(o.x)
    beta, se, t, pv, ll = gls(y, X, lam * (V - D) + D)
    return dict(beta=beta, se=se, t=t, p=pv, lam=lam, ll=ll, n=len(y))
