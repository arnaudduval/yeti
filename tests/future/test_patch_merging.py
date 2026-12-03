"""
Tests for yeti_iga.future.patch_merging.merge_compatible_patches(): merging
several patches' control points by geometric coincidence (not by an
already-shared id), the missing bridge for geometry built one patch at a
time by an external tool with no shared ControlPointManager during
construction -- see the module docstring for the full motivation.
"""

import numpy as np
import pytest

# pylint: disable=no-name-in-module
from yeti_iga.future.bspline import (
    BSpline, BSplineVolume, Patch, ControlPointManager, PatchAssembly,
    GlobalDOFManager, PatchDOFManager, HRefiner,
    Material, Elasticity3D, PatchIntegrator,
)
from yeti_iga.future.patch_merging import merge_compatible_patches

from test_assembly_3d import _embed_and_add_stiffness

W0 = 1.0 / np.sqrt(2.0)


def _independent_unit_cube_patch(x0, y0, z0):
    """A degree-1 unit cube patch at (x0,y0,z0)-(x0+1,y0+1,z0+1), built from
    its OWN private ControlPointManager (not shared with any other patch) --
    the "independently built by an external tool" scenario this module
    bridges. Returns (patch, control_points array, local_shape)."""
    mgr = ControlPointManager(dim=3)
    coords = []
    ids = []
    for iw in range(2):
        for iv in range(2):
            for iu in range(2):
                c = [x0 + iu, y0 + iv, z0 + iw]
                coords.append(c)
                ids.append(mgr.add_point(c))
    kv = np.array([0., 0., 1., 1.])
    tensor = BSplineVolume(BSpline(1, kv), BSpline(1, kv), BSpline(1, kv))
    patch = Patch(tensor, mgr, ids, [2, 2, 2])
    return patch, np.array(coords, dtype=float), [2, 2, 2]


def _attach_dof_managers(patches, n_cp, dofs_per_cp=3):
    """Attach a fresh PatchDOFManager to each (geometry-only) patch, sharing
    one GlobalDOFManager -- construction-time attachment, required since
    PatchAssembly.update_dof_managers() only rebuilds an ALREADY-attached
    PatchDOFManager (see test_assembly_3d.py's
    test_assemble_stiffness_3d_raises_clean_error_without_dof_manager)."""
    gdm = GlobalDOFManager([dofs_per_cp] * n_cp)
    return [
        Patch(p.tensor, p.cp_manager, list(p.global_indices), list(p.local_shape),
              PatchDOFManager(dofs_per_cp, list(p.global_indices), gdm))
        for p in patches
    ]


def test_merge_two_independent_cubes_sharing_a_face():
    """
    Two unit cubes sharing the x=1 face, each built with its OWN private
    ControlPointManager (no shared id at all beforehand) -- merge by
    position, then confirm the merged assembly behaves exactly like the
    already-shared-id fixtures in test_assembly_3d.py: detect_interfaces()
    finds the one interface, and assemble_stiffness() reproduces the manual
    per-patch sum exactly.
    """
    left, cp_left, shape_left = _independent_unit_cube_patch(0, 0, 0)
    right, cp_right, shape_right = _independent_unit_cube_patch(1, 0, 0)

    mgr, global_indices = merge_compatible_patches([cp_left, cp_right])
    assert mgr.n_points == 8 + 8 - 4  # one shared x=1 face, 4 points

    left_m = Patch(left.tensor, mgr, global_indices[0], shape_left)
    right_m = Patch(right.tensor, mgr, global_indices[1], shape_right)

    assembly = PatchAssembly()
    assembly.add_patch(left_m)
    assembly.add_patch(right_m)
    assembly.detect_shared_control_points()
    assembly.detect_interfaces()
    assert len(assembly.get_interfaces()) == 1
    assert len(assembly.get_shared_control_points_map()) == 4

    left_dof, right_dof = _attach_dof_managers([left_m, right_m], mgr.n_points)
    law = Elasticity3D(Material(E=210000.0, nu=0.3))
    K_manual = _embed_and_add_stiffness((left_dof, right_dof), law, mgr.n_points * 3)

    assembly2 = PatchAssembly()
    assembly2.add_patch(left_dof)
    assembly2.add_patch(right_dof)
    assembly2.detect_shared_control_points()
    assembly2.detect_interfaces()
    K_assembled = PatchIntegrator.assemble_stiffness(assembly2, [law, law])

    np.testing.assert_allclose(K_assembled.toarray(), K_manual, rtol=1.e-10, atol=1.e-8)


def test_merge_transposed_interface():
    """
    Same as above, but the right cube's own (u,v) axes at the shared face
    are swapped relative to the left cube's -- the realistic case for
    independently-built patches that were never authored to agree on a
    local parametrization. merge_compatible_patches() only matches
    POSITIONS, so it must not care; detect_interfaces() must still find the
    interface, with transpose=True.
    """
    left, cp_left, shape_left = _independent_unit_cube_patch(0, 0, 0)

    # Right cube built directly (not via the helper) with v0 (fast) -> z,
    # v1 (slow) -> y at its own local axes -- same transpose pattern as
    # test_assembly_3d.py::_build_shared_face_assembly(transpose=True).
    mgr_right = ControlPointManager(dim=3)
    coords_right = []
    ids_right = []
    for a in range(2):       # v1_b (slow) -> physical y
        for b in range(2):   # v0_b (fast) -> physical z
            for iu in range(2):
                c = [1.0 + iu, float(a), float(b)]
                coords_right.append(c)
                ids_right.append(mgr_right.add_point(c))
    kv = np.array([0., 0., 1., 1.])
    tensor_right = BSplineVolume(BSpline(1, kv), BSpline(1, kv), BSpline(1, kv))
    right = Patch(tensor_right, mgr_right, ids_right, [2, 2, 2])

    mgr, global_indices = merge_compatible_patches([cp_left, np.array(coords_right)])
    assert mgr.n_points == 8 + 8 - 4

    left_m = Patch(left.tensor, mgr, global_indices[0], shape_left)
    right_m = Patch(right.tensor, mgr, global_indices[1], [2, 2, 2])

    assembly = PatchAssembly()
    assembly.add_patch(left_m)
    assembly.add_patch(right_m)
    assembly.detect_shared_control_points()
    assembly.detect_interfaces()
    itfs = assembly.get_interfaces()
    assert len(itfs) == 1
    assert itfs[0]['transpose'] is True


def test_merge_nurbs_weights_coincident():
    """
    The octant-of-a-hollow-sphere NURBS geometry (test_nurbs_solid_3d.py),
    built as ONE patch then refined to C0 continuity at u=0.5 via a
    full-multiplicity HRefiner knot insertion -- the exact same, already
    machine-precision-validated construction as
    test_assembly_3d.py::_build_rational_octant_single_c0_patch() /
    _split_c0_patch_in_two(). The difference from that file's version:
    THERE, the two halves are built sharing one ControlPointManager from
    the start; HERE, each half's control points/weights (read off the
    single refined patch, so still provably exact) are inserted into its
    OWN independent, non-overlapping ControlPointManager -- the realistic
    "two separately fit NURBS patches that happen to coincide exactly at
    u=0.5" scenario merge_compatible_patches() needs to bridge.
    """
    def profile(R):
        return [(0.0, R, 1.0), (R, R, W0), (R, 0.0, 1.0)]
    rot = [(1.0, 0.0, 1.0), (1.0, 1.0, W0), (0.0, 1.0, 1.0)]

    mgr0 = ControlPointManager(dim=3)
    n_cp0 = 3 * 3 * 2
    for radius in (1.0, 2.0):
        prof = profile(radius)
        for iv in range(3):
            rx, ry, wv = rot[iv]
            for iu in range(3):
                x_p, z_p, wu = prof[iu]
                mgr0.add_point([x_p * rx, x_p * ry, z_p], w=wu * wv)
    su = BSpline(2, np.array([0., 0., 0., 1., 1., 1.]))
    sv = BSpline(2, np.array([0., 0., 0., 1., 1., 1.]))
    sw = BSpline(1, np.array([0., 0., 1., 1.]))
    patch_c0 = Patch(BSplineVolume(su, sv, sw), mgr0, list(range(n_cp0)), [3, 3, 2])
    HRefiner(direction=0, knot=0.5).refine(patch_c0)
    HRefiner(direction=0, knot=0.5).refine(patch_c0)  # local_shape [5,3,2], C0 at u=0.5

    nu, nv, nw = patch_c0.local_shape
    pu = patch_c0.tensor.components[0].degree
    weights_c0 = patch_c0.cp_manager.weights_view()[patch_c0.global_indices]

    def flat(iu, iv, iw):
        return iu + iv * nu + iw * nu * nv

    def half(iu_range, mgr):
        coords, wts, ids = [], [], []
        for iw in range(nw):
            for iv in range(nv):
                for iu in iu_range:
                    k = flat(iu, iv, iw)
                    coords.append(list(patch_c0.control_point(k)))
                    wts.append(float(weights_c0[k]))
                    ids.append(mgr.add_point(coords[-1], w=wts[-1]))
        return np.array(coords), np.array(wts), ids

    kv_single = np.array([0.] * (pu + 1) + [1.] * (pu + 1))
    kv_v = np.array([0., 0., 0., 1., 1., 1.])
    kv_w = np.array([0., 0., 1., 1.])
    tensor_half = BSplineVolume(BSpline(pu, kv_single), BSpline(2, kv_v), BSpline(1, kv_w))

    cp_a, w_a, _ = half(range(pu + 1), ControlPointManager(dim=3))
    cp_b, w_b, _ = half(range(pu, 2 * pu + 1), ControlPointManager(dim=3))

    mgr, global_indices = merge_compatible_patches([cp_a, cp_b], weights=[w_a, w_b])
    # Each half has (pu+1)*nv*nw = 3*3*2 = 18 points; shared face = nv*nw = 6.
    assert mgr.n_points == cp_a.shape[0] + cp_b.shape[0] - nv * nw  # 18+18-6 = 30

    patch_a_m = Patch(tensor_half, mgr, global_indices[0], [pu + 1, nv, nw])
    patch_b_m = Patch(tensor_half, mgr, global_indices[1], [pu + 1, nv, nw])

    assembly = PatchAssembly()
    assembly.add_patch(patch_a_m)
    assembly.add_patch(patch_b_m)
    assembly.detect_shared_control_points()
    assembly.detect_interfaces()
    assert len(assembly.get_shared_control_points_map()) == 6

    # The merged patches must still evaluate to the EXACT true sphere
    # (control points themselves are generally off the sphere -- that's
    # how a NURBS circular arc works -- so this checks the rational SURFACE,
    # via evaluate_patch_nd_omp(), not raw control point positions).
    # Confirms positions AND weights survived the merge without corruption:
    # a weight mix-up distorts the rational blend, not just relabels points.
    for patch, u_local in ((patch_a_m, (0.1, 0.4, 0.9)), (patch_b_m, (0.1, 0.4, 0.9))):
        su_h, sv_h, sw_h = patch.tensor.components
        for u in u_local:
            for v in (0.15, 0.55, 0.85):
                for w_par, radius in ((0.0, 1.0), (1.0, 2.0)):
                    span = [su_h.find_span(u), sv_h.find_span(v), sw_h.find_span(w_par)]
                    pt = patch.evaluate_patch_nd_omp(
                        np.array([span], dtype=np.int32), np.array([[u, v, w_par]]))[0]
                    assert abs(np.linalg.norm(pt) - radius) < 1.e-10


def test_merge_raises_on_weight_mismatch_at_coincident_position():
    """
    Two points that coincide in position but carry different weights do not
    represent the same C0-compatible NURBS control point -- must raise,
    not silently pick one.
    """
    cp_a = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    cp_b = np.array([[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
    w_a = np.array([1.0, 1.0])
    w_b = np.array([0.70710678, 1.0])  # mismatched weight at the shared point

    with pytest.raises(ValueError, match="different weights"):
        merge_compatible_patches([cp_a, cp_b], weights=[w_a, w_b])


def test_merge_point_shared_by_four_patches():
    """
    Four unit cubes arranged as a 2x2x1 block, each built independently
    (own private ControlPointManager): cube (0,0,0)-(1,0,0)-(0,1,0)-(1,1,0)
    (lower corners given). All four share the SAME vertical edge at
    x=1,y=1 (2 control points, z=0 and z=1) -- a point shared by FOUR
    patches at once, not just two. Confirms the connected-components
    (union-find) step collapses this into ONE global id per edge point,
    not several, and that the 4 pairwise face interfaces (each cube shares
    a full face with its two direct neighbors) are also found correctly.
    """
    positions = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0)]
    built = [_independent_unit_cube_patch(*p) for p in positions]
    patches = [b[0] for b in built]
    cps = [b[1] for b in built]
    shapes = [b[2] for b in built]

    mgr, global_indices = merge_compatible_patches(cps)
    # A 2x2x1 grid of unit cubes has (2+1)*(2+1)*(1+1) = 18 unique corners.
    assert mgr.n_points == 18

    merged_patches = [Patch(patches[i].tensor, mgr, global_indices[i], shapes[i])
                       for i in range(4)]

    assembly = PatchAssembly()
    for p in merged_patches:
        assembly.add_patch(p)
    assembly.detect_shared_control_points()

    shared_map = assembly.get_shared_control_points_map()
    # The two points on the central vertical edge (1,1,0) and (1,1,1) must
    # each be shared by all 4 patches -- not merged into 2 separate ids by
    # mistake, and not left as 4 independent (unmerged) points either.
    # get_shared_control_points_map()'s per-point patch list is not
    # deduplicated (one entry per detected pairing, not per distinct patch)
    # -- compare via set() to count distinct patches sharing each point.
    central_coords = {(1.0, 1.0, 0.0), (1.0, 1.0, 1.0)}
    four_way = [cp_id for cp_id, patch_idxs in shared_map.items() if len(set(patch_idxs)) == 4]
    assert len(four_way) == 2
    for cp_id in four_way:
        assert tuple(mgr.coords_view()[cp_id]) in central_coords
        assert set(shared_map[cp_id]) == {0, 1, 2, 3}

    assembly.detect_interfaces()
    assert len(assembly.get_interfaces()) == 4  # 4 pairwise face interfaces

    dof_patches = _attach_dof_managers(merged_patches, mgr.n_points)
    law = Elasticity3D(Material(E=210000.0, nu=0.3))
    K_manual = _embed_and_add_stiffness(dof_patches, law, mgr.n_points * 3)

    assembly2 = PatchAssembly()
    for p in dof_patches:
        assembly2.add_patch(p)
    assembly2.detect_shared_control_points()
    assembly2.detect_interfaces()
    K_assembled = PatchIntegrator.assemble_stiffness(assembly2, [law] * 4)

    np.testing.assert_allclose(K_assembled.toarray(), K_manual, rtol=1.e-10, atol=1.e-8)


if __name__ == '__main__':
    test_merge_two_independent_cubes_sharing_a_face()
    test_merge_transposed_interface()
    test_merge_nurbs_weights_coincident()
    test_merge_raises_on_weight_mismatch_at_coincident_position()
    test_merge_point_shared_by_four_patches()
