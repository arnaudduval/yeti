"""
Merge several patches' control points into one shared ControlPointManager,
by geometric coincidence rather than by an already-shared id.

PatchAssembly.detect_shared_control_points()/detect_interfaces() require
patches to already reference the same control point ids through a common
ControlPointManager -- the usual way this happens in this codebase is that
every patch is built from one shared manager from the start (the memoization
pattern used throughout tests/future/*.py: a dict keyed by rounded
coordinates, consulted before every add_point() call).

That pattern breaks down for geometry built by an external tool one patch at
a time, with no opportunity to consult a shared manager during construction
-- each patch ends up with its own independent point numbering, coincident
with its neighbors' only in physical position. merge_compatible_patches()
is the missing bridge for that case: feed it each patch's own (u-fastest)
control points, get back one shared ControlPointManager and a per-patch
global_indices list, ready for Patch(tensor_i, mgr, global_indices_i,
local_shape_i) and PatchAssembly as usual.

This module stays free of any dependency beyond numpy/scipy (already a hard
YETI dependency via scipy.sparse.linalg) -- in particular, no geomdl import
here. A tool-specific adapter (e.g. reading geomdl.BSpline.Volume.ctrlpts,
which is v-fastest ordered -- NOT u-fastest like every array this function
and the rest of yeti_iga.future expect -- so the caller must reorder before
calling this) belongs in that tool's own integration code, not here.
"""

from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .bspline import ControlPointManager


def merge_compatible_patches(control_points, weights=None, tol=1.e-6, dim=3):
    """
    Build one shared ControlPointManager from several patches' own control
    points, merging points that coincide (within `tol`) across patches --
    including a point/edge shared by three, four or more patches at once
    (handled via connected-component grouping, not pairwise merging: if A
    coincides with B and B with C, A/B/C end up in the SAME group even if
    the nearest-neighbor search never directly reports A and C as a pair).

    Parameters
    ----------
    control_points : sequence of array_like, shape (n_cp_i, dim)
        One array per patch, in u-fastest flat order (the same order
        Patch.control_point()/local_shape expect) -- physical coordinates,
        not yet referencing any shared manager.
    weights : sequence of array_like, shape (n_cp_i,), optional
        One array per patch (or None entries for a non-rational patch,
        or the whole argument None if every patch is non-rational).
        Points merged into the same group must carry the same weight
        (within `tol`): a position match with a weight mismatch means the
        two patches do NOT represent the same C0-compatible NURBS
        interface, however close their control points sit -- raised as a
        ValueError rather than silently picking one weight, since silently
        guessing would produce a subtly wrong rational basis rather than a
        visibly broken one.
    tol : float, default 1e-6
        Coincidence tolerance, in the same physical units as
        `control_points`. Tighter than facelam's own 1e-4 FE-node-merge
        tolerance (facelam/cad/abaqus_bc.py) since control points coming
        directly out of a geometry construction pipeline (no sampling/
        discretization step) should coincide far closer to machine
        precision than discretized FE nodes do.
    dim : int, default 3
        Physical space dimension, passed through to ControlPointManager.

    Returns
    -------
    mgr : ControlPointManager
        Shared manager, one entry per merged group.
    global_indices : list of list of int
        One list per input patch (same order as `control_points`), each
        entry local position -> global id in `mgr`.
    """
    n_patches = len(control_points)
    control_points = [np.asarray(cp, dtype=float) for cp in control_points]
    if weights is None:
        weights = [None] * n_patches
    rational = any(w is not None for w in weights)
    if rational:
        weights = [np.ones(cp.shape[0]) if w is None else np.asarray(w, dtype=float)
                   for cp, w in zip(control_points, weights)]

    all_points = np.vstack(control_points)
    # provenance[k] = (patch index, local position) of all_points[k]
    provenance = [(i, j) for i, cp in enumerate(control_points) for j in range(cp.shape[0])]
    patch_of = np.array([p[0] for p in provenance])
    n_total = all_points.shape[0]

    tree = cKDTree(all_points)
    pairs = tree.query_pairs(tol, output_type='ndarray')
    # Only ever merge points belonging to DIFFERENT input patches. A single
    # patch's own control net can legitimately have several distinct local
    # positions sit at the exact same physical point with DIFFERENT weights
    # -- e.g. the pole of a surface-of-revolution NURBS patch, where every
    # value of the "rotation" direction collapses to one physical point but
    # each still needs its own basis function/weight for the rational blend
    # to evaluate correctly there. Those must never be merged into a single
    # global id (that would silently drop basis functions, not just
    # relabel points) -- only cross-patch coincidences are real interfaces.
    if len(pairs) > 0:
        pairs = pairs[patch_of[pairs[:, 0]] != patch_of[pairs[:, 1]]]

    if rational:
        all_weights = np.concatenate(weights)
        for a, b in pairs:
            if abs(all_weights[a] - all_weights[b]) > tol:
                pi, pj = provenance[a], provenance[b]
                raise ValueError(
                    f"merge_compatible_patches: control points at patch {pi[0]} "
                    f"local index {pi[1]} and patch {pj[0]} local index {pj[1]} "
                    f"coincide in position (within tol={tol}) but have different "
                    f"weights ({all_weights[a]!r} vs {all_weights[b]!r}) -- this is "
                    "not a valid C0-compatible NURBS interface.")

    # Connected components over the "coincident" graph -- the N-way merge:
    # a point shared by 3+ patches collapses to one group via transitive
    # closure, not just the pairs query_pairs happened to report directly.
    if len(pairs) > 0:
        rows, cols = pairs[:, 0], pairs[:, 1]
        graph = coo_matrix((np.ones(len(pairs)), (rows, cols)), shape=(n_total, n_total))
        _, labels = connected_components(graph, directed=False)
    else:
        labels = np.arange(n_total)

    mgr = ControlPointManager(dim=dim)
    group_to_global_id = {}
    global_indices = [[0] * cp.shape[0] for cp in control_points]

    for k in range(n_total):
        label = labels[k]
        if label not in group_to_global_id:
            w = float(all_weights[k]) if rational else 1.0
            group_to_global_id[label] = mgr.add_point(list(all_points[k]), w=w)
        i, j = provenance[k]
        global_indices[i][j] = group_to_global_id[label]

    return mgr, global_indices
