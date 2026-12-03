"""
Tests for 3D (BSplineVolume) multi-patch interface detection and refinement
propagation: PatchAssembly.detect_interfaces()/refine_with_propagation() for
patches sharing a FACE (ndim == 3), generalizing the existing 2D (shared
edge) tests in test_assembly.py / test_h_refinement.py.

A 3D face has TWO varying directions, so two matching faces can correspond
in up to 8 ways (the symmetry group of a rectangle): axis transpose x
independent per-axis reversal -- the real new complexity relative to a 2D
edge's single varying direction (only "same order"/"reversed").
"""

import numpy as np
import pytest

# pylint: disable=no-name-in-module
from yeti_iga.future.bspline import (
    BSpline, BSplineVolume, Patch, ControlPointManager, PatchAssembly,
    GlobalDOFManager, PatchDOFManager, SubdivisionRefiner, HRefiner, IGABasis1D,
    Material, Elasticity3D, PatchIntegrator, ConstantTraction3D, BoundaryLoadSpec3D,
)

W0 = 1.0 / np.sqrt(2.0)


def _refine_1d_fn(patch, direction, protected_ids):
    SubdivisionRefiner(direction=direction, n_levels=1).refine_1d(patch, protected_ids)


def _build_shared_face_assembly(transpose=False, with_dofs=False):
    """
    Two unit-cube BSplineVolume patches (degree 1, 1 element/direction)
    sharing the x=1 face: left x in [0,1], right x in [1,2]. If
    transpose=True, right's own (v0, v1) axes at that face are deliberately
    swapped relative to left's (its v0, the fast/direction-1 axis, holds
    physical z instead of y) to exercise the 8-way matching logic instead
    of only the trivial identity case.
    """
    mgr = ControlPointManager(dim=3)
    coords = {}

    def add(x, y, z):
        key = (x, y, z)
        if key not in coords:
            coords[key] = mgr.add_point([x, y, z])
        return coords[key]

    left_ids = []
    for iw in range(2):
        for iv in range(2):
            for iu in range(2):
                left_ids.append(add(float(iu), float(iv), float(iw)))

    right_ids = []
    if not transpose:
        for iw in range(2):
            for iv in range(2):
                for iu in range(2):
                    right_ids.append(add(float(iu + 1), float(iv), float(iw)))
    else:
        for a in range(2):      # v1_b (slow) -> physical y
            for b in range(2):  # v0_b (fast) -> physical z
                for iu in range(2):
                    right_ids.append(add(float(iu + 1), float(a), float(b)))

    kv = np.array([0., 0., 1., 1.])

    dof_manager = GlobalDOFManager([3] * mgr.n_points) if with_dofs else None

    def make_patch(ids):
        tensor = BSplineVolume(BSpline(1, kv), BSpline(1, kv), BSpline(1, kv))
        if with_dofs:
            pdm = PatchDOFManager(3, ids, dof_manager)
            return Patch(tensor, mgr, ids, [2, 2, 2], pdm)
        return Patch(tensor, mgr, ids, [2, 2, 2])

    patch_left = make_patch(left_ids)
    patch_right = make_patch(right_ids)

    assembly = PatchAssembly()
    assembly.add_patch(patch_left)
    assembly.add_patch(patch_right)
    assembly.detect_shared_control_points()
    assembly.detect_interfaces()
    if with_dofs:
        return assembly, patch_left, patch_right, dof_manager
    return assembly, patch_left, patch_right


def test_detect_interfaces_3d_identity():
    assembly, _, _ = _build_shared_face_assembly(transpose=False)
    itfs = assembly.get_interfaces()
    assert len(itfs) == 1
    itf = itfs[0]
    assert itf['ndim'] == 3
    assert itf['varying_directions_a'] == (1, 2)
    assert itf['varying_directions_b'] == (1, 2)
    assert itf['transpose'] is False
    assert itf['reverse_0'] is False
    assert itf['reverse_1'] is False


def test_detect_interfaces_3d_transpose():
    assembly, _, _ = _build_shared_face_assembly(transpose=True)
    itfs = assembly.get_interfaces()
    assert len(itfs) == 1
    assert itfs[0]['transpose'] is True


def test_refine_with_propagation_3d_both_axes_identity():
    assembly, patch_left, patch_right = _build_shared_face_assembly(transpose=False)

    # A 3D face has two varying directions (1 and 2 here) -- propagate each
    # separately, the stored orientation is reused unchanged by the second call.
    assembly.refine_with_propagation(patch_index=0, direction=1, refine_1d_fn=_refine_1d_fn)
    assembly.refine_with_propagation(patch_index=0, direction=2, refine_1d_fn=_refine_1d_fn)

    assert patch_left.local_shape == [2, 3, 3]
    assert patch_right.local_shape == [2, 3, 3]

    face_left = patch_left.boundary_control_points(0, 1)
    face_right = patch_right.boundary_control_points(0, 0)
    ids_left = [patch_left.global_indices[i] for i in face_left]
    ids_right = [patch_right.global_indices[i] for i in face_right]
    assert ids_left == ids_right  # identity case: same traversal order too

    coords_left = [patch_left.control_point(i) for i in face_left]
    coords_right = [patch_right.control_point(i) for i in face_right]
    for a, b in zip(coords_left, coords_right):
        np.testing.assert_allclose(a, b)


def test_refine_with_propagation_3d_both_axes_transpose():
    assembly, patch_left, patch_right = _build_shared_face_assembly(transpose=True)

    assembly.refine_with_propagation(patch_index=0, direction=1, refine_1d_fn=_refine_1d_fn)
    assembly.refine_with_propagation(patch_index=0, direction=2, refine_1d_fn=_refine_1d_fn)

    face_left = patch_left.boundary_control_points(0, 1)
    face_right = patch_right.boundary_control_points(0, 0)
    ids_left = {patch_left.global_indices[i] for i in face_left}
    ids_right = {patch_right.global_indices[i] for i in face_right}
    # Transposed case: each patch keeps its OWN local traversal convention
    # after the merge, so the two id lists aren't expected to match
    # element-wise -- only as sets (the shared-id merge is what matters).
    assert ids_left == ids_right
    assert len(face_left) == len(face_right) == 9


def test_detect_interfaces_3d_incompatible_ordering_throws():
    """
    Shared ids match as a SET but their arrangement is not any of the 8
    rectangle symmetries (mirrors the 2D "incompatible ordering" check,
    generalized from 2 possible orderings to 8).
    """
    mgr = ControlPointManager(dim=3)
    left_ids = [mgr.add_point([float(iu), float(iv), float(iw)])
                for iw in range(2) for iv in range(2) for iu in range(2)]

    private = [mgr.add_point([2.0, y, z]) for y, z in [(0, 0), (1, 0), (0, 1), (1, 1)]]
    right_ids = [0] * 8
    right_ids[0], right_ids[1] = 1, private[0]
    right_ids[2], right_ids[3] = 7, private[1]   # scrambled (left has 3 here)
    right_ids[4], right_ids[5] = 5, private[2]
    right_ids[6], right_ids[7] = 3, private[3]   # scrambled (left has 7 here)

    kv = np.array([0., 0., 1., 1.])

    def make_patch(ids):
        return Patch(BSplineVolume(BSpline(1, kv), BSpline(1, kv), BSpline(1, kv)),
                     mgr, ids, [2, 2, 2])

    patch_left = make_patch(left_ids)
    patch_right = make_patch(right_ids)

    assembly = PatchAssembly()
    assembly.add_patch(patch_left)
    assembly.add_patch(patch_right)
    assembly.detect_shared_control_points()
    try:
        assembly.detect_interfaces()
        assert False, "expected a RuntimeError for incompatible 3D boundary ordering"
    except RuntimeError:
        pass


def _embed_and_add_stiffness(patches, law, n_dof):
    """
    Manually build a global stiffness matrix from each patch's own
    integrator.integrate_stiffness(). For a patch carrying a PatchDOFManager,
    that single-patch matrix is NOT local-CP-indexed (0..n_cp*dofs_per_cp-1)
    -- PatchIntegrator::localTotalDofs() (PatchIntegrator.hpp) already sizes
    and places every entry at the patch's TRUE GLOBAL dof positions, just
    truncated to (this patch's own highest global dof + 1) rather than the
    full assembly size. So combining several patches' matrices is a plain
    embed-and-add of each (smaller) matrix into the top-left corner of the
    full-size target -- NOT a scatter through local_to_global indices (that
    would re-index already-global row/col positions as if they were local
    ones, silently reading the wrong entries; confirmed empirically to
    produce a matrix that is still symmetric -- so a symmetry-only check
    would not catch it -- but numerically wrong, very different in norm from
    the correct one). This is exactly what PatchIntegrator.assemble_stiffness()
    does internally per patch; see test_assemble_stiffness_3d_matches_manual_sum().
    """
    K = np.zeros((n_dof, n_dof))
    for patch in patches:
        su, sv, sw = patch.tensor.components
        basis_u = IGABasis1D.build(su, su.degree + 1)
        basis_v = IGABasis1D.build(sv, sv.degree + 1)
        basis_w = IGABasis1D.build(sw, sw.degree + 1)
        integrator = PatchIntegrator(patch, basis_u, basis_v, basis_w, law)
        K_local = integrator.integrate_stiffness().toarray()
        sz = K_local.shape[0]
        K[:sz, :sz] += K_local
    return K


def test_merged_3d_interface_dof_managers_and_stiffness():
    """
    End to end: detect + propagate-refine a 3D face interface on both of
    its varying directions, update DOF managers so the merged boundary CPs
    get shared dofs, then assemble the stiffness matrix (embed-and-add, see
    _embed_and_add_stiffness()) and check it's symmetric -- a topological/
    assembly-integrity patch test (not a new physics check; the
    single-patch 3D stiffness kernel itself is already validated in
    test_stiffness_3d.py).
    """
    assembly, patch_left, patch_right, global_dof_manager = _build_shared_face_assembly(
        transpose=False, with_dofs=True)

    assembly.refine_with_propagation(patch_index=0, direction=1, refine_1d_fn=_refine_1d_fn)
    assembly.refine_with_propagation(patch_index=0, direction=2, refine_1d_fn=_refine_1d_fn)
    assembly.update_dof_managers(global_dof_manager, dofs_per_cp=3)

    law = Elasticity3D(Material(E=210000.0, nu=0.3))
    n_dof = global_dof_manager.n_control_points() * 3
    K = _embed_and_add_stiffness((patch_left, patch_right), law, n_dof)

    np.testing.assert_allclose(K, K.T, atol=1e-6)
    # Merged interface CPs must carry the SAME global dofs on both patches.
    shared_map = assembly.get_shared_control_points_map()
    assert len(shared_map) == 9  # the fully-merged 3x3 shared face
    for cp_id, patch_indices in shared_map.items():
        expected = global_dof_manager.get_dof_indices(cp_id)
        for pidx in patch_indices:
            patch = patch_left if pidx == 0 else patch_right
            local_pos = patch.global_indices.index(cp_id)
            assert patch.dof_manager.get_global_dof_indices(local_pos) == expected


def test_assemble_stiffness_3d_matches_manual_sum():
    """
    PatchIntegrator.assemble_stiffness(assembly, laws) is already validated
    for 2D (test_multipatch_stiffness.py, against a legacy reference) but
    had never been exercised for 3D (BSplineVolume) patches -- its generic
    assembleGeneric() dispatch on patch ndim is existing code, but untested
    for ndim==3 specifically. No legacy 3D reference exists (same situation
    as the rest of this module's 3D work), so this cross-checks the
    ready-made API against the manual embed-and-add construction
    (_embed_and_add_stiffness()) -- two independent ways to build the same
    global K.
    """
    assembly, patch_left, patch_right, global_dof_manager = _build_shared_face_assembly(
        transpose=False, with_dofs=True)

    assembly.refine_with_propagation(patch_index=0, direction=1, refine_1d_fn=_refine_1d_fn)
    assembly.refine_with_propagation(patch_index=0, direction=2, refine_1d_fn=_refine_1d_fn)
    assembly.update_dof_managers(global_dof_manager, dofs_per_cp=3)

    law = Elasticity3D(Material(E=210000.0, nu=0.3))
    n_dof = global_dof_manager.n_control_points() * 3
    K_manual = _embed_and_add_stiffness((patch_left, patch_right), law, n_dof)

    K_assembled = PatchIntegrator.assemble_stiffness(assembly, [law, law]).toarray()

    np.testing.assert_allclose(K_assembled, K_manual, rtol=1.e-10, atol=1.e-8)


def test_assemble_boundary_load_3d_matches_manual_sum():
    """
    Same cross-check as test_assemble_stiffness_3d_matches_manual_sum(), for
    PatchIntegrator.assemble_boundary_load_3d() -- also never exercised for a
    multi-patch 3D assembly before. Load is applied to patch_right's OUTER
    face only (x=2, direction=0 side=1 -- side 0 is the shared interface
    with patch_left). Like integrate_stiffness(), integrate_boundary_load_3d()
    on a dof-manager-attached patch already returns a vector indexed by TRUE
    global dofs (just truncated to this patch's own highest dof + 1, per
    PatchIntegrator::localTotalDofs()) -- so the manual reference is that
    vector embedded directly into the full-size target, not scattered
    through a local-CP loop (every entry beyond patch_right's own truncated
    size is exactly zero, since no other patch is loaded).
    """
    assembly, patch_left, patch_right, global_dof_manager = _build_shared_face_assembly(
        transpose=False, with_dofs=True)

    assembly.refine_with_propagation(patch_index=0, direction=1, refine_1d_fn=_refine_1d_fn)
    assembly.refine_with_propagation(patch_index=0, direction=2, refine_1d_fn=_refine_1d_fn)
    assembly.update_dof_managers(global_dof_manager, dofs_per_cp=3)

    traction = ConstantTraction3D(np.array([0.0, 0.0, -500.0]))
    n_dof = global_dof_manager.n_control_points() * 3

    su, sv, sw = patch_right.tensor.components
    basis_u = IGABasis1D.build(su, su.degree + 1)
    basis_v = IGABasis1D.build(sv, sv.degree + 1)
    basis_w = IGABasis1D.build(sw, sw.degree + 1)
    law = Elasticity3D(Material(E=210000.0, nu=0.3))
    integrator = PatchIntegrator(patch_right, basis_u, basis_v, basis_w, law)
    F_local = np.asarray(integrator.integrate_boundary_load_3d(0, 1, traction))

    F_manual = np.zeros(n_dof)
    F_manual[:F_local.shape[0]] += F_local

    assert np.linalg.norm(F_manual) > 0.0  # sanity: the load is non-trivial

    spec = BoundaryLoadSpec3D(patch_index=1, direction=0, side=1, traction=traction)
    F_assembled = PatchIntegrator.assemble_boundary_load_3d(assembly, [spec])

    np.testing.assert_allclose(F_assembled, F_manual, rtol=1.e-10, atol=1.e-8)


def test_compact_before_update_dof_managers_avoids_orphaned_dofs():
    """
    A real gotcha when refine_with_propagation() is called for several
    directions on a patch with multiple interfaces (only one here, but the
    same thing happens with more -- see the 5-cube "plus" assembly in
    19_multipatch_3d_refinement_propagation.ipynb): the shared
    ControlPointManager ends up with MORE control point ids than any patch
    actually references afterwards (confirmed directly: for this fixture,
    mgr.n_points is 73, but only 36 ids appear in the union of both patches'
    global_indices -- 37 orphaned ids, a normal byproduct of each side's
    independent refinement before the propagation merge step reconciles
    them). PatchAssembly.update_dof_managers() grows the GlobalDOFManager to
    cover EVERY id up to the highest one referenced (not the COUNT actually
    referenced), so those orphaned ids silently get real DOF slots that no
    patch ever contributes stiffness to -- exact zero rows/columns in the
    assembled K, i.e. spurious zero-energy modes on top of the genuine 6
    rigid-body ones. The global K stays symmetric and PatchIntegrator.
    assemble_stiffness() still agrees with a manual per-patch sum (both
    reproduce the SAME inflated, orphan-including system) -- so this is
    invisible to a symmetry check or a self-consistency check alike, and
    only shows up once you actually try to solve something (the resulting
    system is singular) or, as here, count rigid body modes directly.

    PatchAssembly.compact() ("reclaim memory orphaned by repeated
    refinements of shared patches") is the documented fix -- called here
    BEFORE update_dof_managers(), not after: update_dof_managers()'s own
    docstring says to call it before compact() to avoid desynchronizing an
    ALREADY-built GlobalDOFManager against ids compact() is about to change,
    but that concern doesn't apply when no meaningful DOF assignment has
    happened yet (only the per-patch PatchDOFManager stub every patch needs
    from construction, see the geometry section of the notebook referenced
    above) -- confirmed directly: compact-then-update gives exactly 6 zero
    eigenvalues (correct), matching the fixture's elsewhere-used reference
    patterns.
    """
    assembly, patch_left, patch_right, global_dof_manager = _build_shared_face_assembly(
        transpose=False, with_dofs=True)

    assembly.refine_with_propagation(patch_index=0, direction=1, refine_1d_fn=_refine_1d_fn)
    assembly.refine_with_propagation(patch_index=0, direction=2, refine_1d_fn=_refine_1d_fn)

    assembly.compact()
    assembly.update_dof_managers(global_dof_manager, dofs_per_cp=3)

    law = Elasticity3D(Material(E=210000.0, nu=0.3))
    n_dof = global_dof_manager.n_control_points() * 3
    K = PatchIntegrator.assemble_stiffness(assembly, [law, law]).toarray()

    eigvals = np.linalg.eigvalsh(K)
    n_near_zero = np.sum(np.abs(eigvals) < 1.e-6 * eigvals[-1])
    assert n_near_zero == 6, (
        f"expected exactly 6 rigid-body-mode zero eigenvalues, got {n_near_zero} "
        f"out of {n_dof} -- orphaned control points were not reclaimed before "
        f"DOF assignment")


def test_assemble_stiffness_3d_raises_clean_error_without_dof_manager():
    """
    PatchIntegrator::localTotalDofs() (called first thing by every
    integrate*()/assemble*() entry point, before any Gauss-loop code that
    would otherwise dereference patch_.dof_manager itself) now raises a
    catchable error for a patch built with no PatchDOFManager attached,
    instead of segfaulting. This was a real, previously-hit crash:
    PatchAssembly.update_dof_managers() only rebuilds an ALREADY-attached
    PatchDOFManager (it skips a patch that has none -- confirmed directly
    in PatchAssembly.hpp's `if (!patch->dof_manager) continue;`), so a
    patch added without one stays without one forever.
    """
    mgr = ControlPointManager(dim=3)
    coords = {}

    def add(x, y, z):
        key = (x, y, z)
        if key not in coords:
            coords[key] = mgr.add_point([x, y, z])
        return coords[key]

    def cube_ids(x0):
        return [add(x0 + iu, iv, iw) for iw in range(2) for iv in range(2) for iu in range(2)]

    kv = np.array([0., 0., 1., 1.])
    tensor = BSplineVolume(BSpline(1, kv), BSpline(1, kv), BSpline(1, kv))
    # Deliberately NO PatchDOFManager (the pre-fix crash trigger).
    left = Patch(tensor, mgr, cube_ids(0.0), [2, 2, 2])
    right = Patch(tensor, mgr, cube_ids(1.0), [2, 2, 2])

    assembly = PatchAssembly()
    assembly.add_patch(left)
    assembly.add_patch(right)
    assembly.detect_shared_control_points()
    assembly.detect_interfaces()

    law = Elasticity3D(Material(E=210000.0, nu=0.3))
    with pytest.raises(ValueError, match="no PatchDOFManager attached"):
        PatchIntegrator.assemble_stiffness(assembly, [law, law])


def _build_rational_octant_single_c0_patch():
    """
    The octant-of-a-hollow-sphere NURBS geometry (test_nurbs_solid_3d.py),
    degree (2,2,1), as ONE patch -- but with a knot inserted TWICE at u=0.5
    (HRefiner(direction=0, knot=0.5).refine(patch), called twice with the
    SAME value): the first call raises multiplicity 0->1 (C^1, the default
    "smooth" h-refinement), the second raises it 1->2 (= the degree), which
    drops continuity to C^0 there -- position-continuous but with an
    independent tangent on each side, EXACTLY the continuity a genuine
    2-patch interface has (two patches glued only by a shared boundary
    control point, not by any smoothness-enforcing shared neighbor).

    This is the key trick behind
    test_multipatch_nurbs_3d_matches_single_c0_patch() below: a single
    patch with a full-multiplicity interior knot and a 2-patch assembly
    split at that same knot represent the IDENTICAL function space (same
    physical geometry, same continuity everywhere) -- not just a similar
    discretization -- so their stiffness matrices must match exactly, not
    just approximately. Returns the refined (30-control-point) patch,
    geometry only (no dof manager).
    """
    def profile(R):
        return [(0.0, R, 1.0), (R, R, W0), (R, 0.0, 1.0)]
    rot = [(1.0, 0.0, 1.0), (1.0, 1.0, W0), (0.0, 1.0, 1.0)]

    mgr = ControlPointManager(dim=3)
    n_cp = 3 * 3 * 2
    for radius in (1.0, 2.0):
        prof = profile(radius)
        for iv in range(3):
            rx, ry, wv = rot[iv]
            for iu in range(3):
                x_p, z_p, wu = prof[iu]
                mgr.add_point([x_p * rx, x_p * ry, z_p], w=wu * wv)

    su = BSpline(2, np.array([0., 0., 0., 1., 1., 1.]))
    sv = BSpline(2, np.array([0., 0., 0., 1., 1., 1.]))
    sw = BSpline(1, np.array([0., 0., 1., 1.]))
    patch = Patch(BSplineVolume(su, sv, sw), mgr, list(range(n_cp)), [3, 3, 2])

    HRefiner(direction=0, knot=0.5).refine(patch)
    HRefiner(direction=0, knot=0.5).refine(patch)
    return patch


def _split_c0_patch_in_two(patch_c0):
    """
    Build a 2-patch PatchAssembly representing the EXACT same geometry/
    weights as `patch_c0` (a single C^0-at-u=0.5 patch from
    _build_rational_octant_single_c0_patch()), by literally copying its own
    (u-fastest) control points/weights into a fresh, shared
    ControlPointManager and partitioning them by u-index: iu in [0, p_u] for
    the "left" half-patch, iu in [p_u, 2*p_u] for "right" -- iu=p_u (the
    control point exactly AT the C^0 knot) is reused by both, becoming the
    shared boundary control point PatchAssembly.detect_interfaces() finds.
    Each half is degree (p_u, p_v, p_w), a single Bezier element in u (its
    own local knot vector [0]*(p_u+1)+[1]*(p_u+1) -- patches never need to
    share a parametrization, only matching physical geometry).

    Crucially, this new ControlPointManager's global ids are assigned in
    the SAME order (hence the SAME values) as `patch_c0`'s own flat
    u-fastest index -- so a GlobalDOFManager built the same way for both
    representations gives IDENTICAL dof numbering, letting
    test_multipatch_nurbs_3d_matches_single_c0_patch() compare the two
    assembled systems directly, with no permutation.
    """
    nu, nv, nw = patch_c0.local_shape
    pu, pv_, pw = (s.degree for s in patch_c0.tensor.components)
    assert nu == 2 * pu + 1

    def flat(iu, iv, iw):
        return iu + iv * nu + iw * nu * nv

    mgr = ControlPointManager(dim=3)
    weights = patch_c0.cp_manager.weights_view()[patch_c0.global_indices]
    for i in range(patch_c0.n_cp):
        mgr.add_point(list(patch_c0.control_point(i)), w=float(weights[i]))

    left_ids, right_ids = [], []
    for iw in range(nw):
        for iv in range(nv):
            for iu in range(pu + 1):
                left_ids.append(flat(iu, iv, iw))
    for iw in range(nw):
        for iv in range(nv):
            for iu in range(pu, 2 * pu + 1):
                right_ids.append(flat(iu, iv, iw))

    kv_single = np.array([0.] * (pu + 1) + [1.] * (pu + 1))
    kv_v = np.array([0., 0., 0., 1., 1., 1.])
    kv_w = np.array([0., 0., 1., 1.])
    tensor_half = BSplineVolume(BSpline(pu, kv_single), BSpline(pv_, kv_v), BSpline(pw, kv_w))

    left = Patch(tensor_half, mgr, left_ids, [pu + 1, nv, nw])
    right = Patch(tensor_half, mgr, right_ids, [pu + 1, nv, nw])

    assembly = PatchAssembly()
    assembly.add_patch(left)
    assembly.add_patch(right)
    assembly.detect_shared_control_points()
    assembly.detect_interfaces()
    return assembly, left, right


def test_multipatch_nurbs_3d_matches_single_c0_patch():
    """
    The NURBS 3D kernels (test_nurbs_solid_3d.py) and the 3D multi-patch
    assembly API (assemble_stiffness()/assemble_boundary_load_3d(), this
    file) were each validated separately with B-spline-only multi-patch
    fixtures or NURBS-but-single-patch fixtures -- never together. This is
    the first direct check that a multi-patch assembly with a genuinely
    RATIONAL (NURBS) interface -- shared control points carrying weight
    != 1 -- assembles correctly for linear elasticity.

    Comparing against an independently-built reference (e.g. a different
    NURBS solid solved by hand) would only show approximate agreement
    (different discretizations). Instead, _build_rational_octant_single_c0_patch()
    builds a SINGLE patch with a full-multiplicity (C^0) interior knot, and
    _split_c0_patch_in_two() splits it into two patches at that exact same
    knot -- both represent the IDENTICAL function space, so
    assemble_stiffness()/assemble_boundary_load_3d() on the 2-patch
    assembly must reproduce the single patch's integrate_stiffness()/
    integrate_boundary_load_3d() EXACTLY (to floating-point noise), not
    just approximately -- confirmed directly with no dof permutation
    needed (both representations are built with identical global cp id
    numbering, see _split_c0_patch_in_two()'s docstring).
    """
    patch_c0 = _build_rational_octant_single_c0_patch()
    assembly, left, right = _split_c0_patch_in_two(patch_c0)

    n_cp = patch_c0.n_cp
    assert left.n_cp + right.n_cp - len(assembly.get_shared_control_points_map()) == n_cp

    gdm_ref = GlobalDOFManager([3] * n_cp)
    pdm_ref = PatchDOFManager(3, list(range(n_cp)), gdm_ref)
    patch_ref = Patch(patch_c0.tensor, patch_c0.cp_manager,
                       list(patch_c0.global_indices), list(patch_c0.local_shape), pdm_ref)

    gdm_assembly = GlobalDOFManager([3] * n_cp)
    left = Patch(left.tensor, left.cp_manager, list(left.global_indices), list(left.local_shape),
                 PatchDOFManager(3, list(left.global_indices), gdm_assembly))
    right = Patch(right.tensor, right.cp_manager, list(right.global_indices), list(right.local_shape),
                  PatchDOFManager(3, list(right.global_indices), gdm_assembly))
    assembly = PatchAssembly()
    assembly.add_patch(left)
    assembly.add_patch(right)
    assembly.detect_shared_control_points()
    assembly.detect_interfaces()

    law = Elasticity3D(Material(E=210000.0, nu=0.3))
    su_r, sv_r, sw_r = patch_ref.tensor.components
    basis_u = IGABasis1D.build(su_r, su_r.degree + 1)
    basis_v = IGABasis1D.build(sv_r, sv_r.degree + 1)
    basis_w = IGABasis1D.build(sw_r, sw_r.degree + 1)
    integrator_ref = PatchIntegrator(patch_ref, basis_u, basis_v, basis_w, law)

    K_ref = integrator_ref.integrate_stiffness()
    K_2patch = PatchIntegrator.assemble_stiffness(assembly, [law, law])
    np.testing.assert_allclose(K_2patch.toarray(), K_ref.toarray(), rtol=1.e-10, atol=1.e-8)

    # Boundary load on the outer face (u=1 for the reference patch, the
    # "right" sub-patch's own outer face, direction=0 side=1 for both --
    # side 0 of "right" is the shared C0 interface).
    traction = ConstantTraction3D(np.array([0.0, 0.0, -500.0]))
    F_ref = np.asarray(integrator_ref.integrate_boundary_load_3d(0, 1, traction))
    spec = BoundaryLoadSpec3D(patch_index=1, direction=0, side=1, traction=traction)
    F_2patch = np.asarray(PatchIntegrator.assemble_boundary_load_3d(assembly, [spec]))
    np.testing.assert_allclose(F_2patch, F_ref, rtol=1.e-10, atol=1.e-8)
    assert np.linalg.norm(F_ref) > 0.0  # sanity: the load is non-trivial


if __name__ == '__main__':
    test_detect_interfaces_3d_identity()
    test_detect_interfaces_3d_transpose()
    test_refine_with_propagation_3d_both_axes_identity()
    test_refine_with_propagation_3d_both_axes_transpose()
    test_detect_interfaces_3d_incompatible_ordering_throws()
    test_merged_3d_interface_dof_managers_and_stiffness()
    test_assemble_stiffness_3d_matches_manual_sum()
    test_assemble_boundary_load_3d_matches_manual_sum()
    test_compact_before_update_dof_managers_avoids_orphaned_dofs()
    test_assemble_stiffness_3d_raises_clean_error_without_dof_manager()
    test_multipatch_nurbs_3d_matches_single_c0_patch()
