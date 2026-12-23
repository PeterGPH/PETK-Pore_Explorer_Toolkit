"""Benchmark hooks: the sharp-walled cylinder, PETSc options, solve diagnostics and residuals."""
import json

import numpy as np
import pytest

from sem.pore_geometry import CylindricalPore

BULK, MEMBRANE = 1.12, 1e-8
KW = dict(pore_radius=20.0, membrane_half_thickness=25.0, bulk_conductivity=BULK,
          membrane_conductivity=MEMBRANE)


def _grid(n=25, half=60.0):
    ax = np.linspace(-half, half, n)
    return np.meshgrid(ax, ax, ax, indexing="ij")


def test_sharp_cylinder_is_a_step_at_the_nominal_wall():
    X, Y, Z = _grid()
    pore = CylindricalPore(X, Y, Z, wall_profile="sharp", **KW)
    sigma = pore.get_conductivity_interpolator()
    solid = pore.get_membrane_conductivity()
    pts = np.array([[19.999, 0, 0], [20.001, 0, 0], [30, 0, 24.999], [30, 0, 25.001],
                    [0, 0, 0], [0, 50, 0], [14.0, 14.0, 0.0], [14.2, 14.2, 0.0]])
    np.testing.assert_array_equal(sigma(pts), [BULK, solid, solid, BULK, BULK, solid, BULK, solid])
    assert sigma(pts.reshape(2, 4, 3)).shape == (2, 4)
    # the SEM profile of the same pore is a ramp: below bulk just inside the bore
    sem_sigma = CylindricalPore(X, Y, Z, **KW).get_conductivity_interpolator()
    assert sem_sigma(pts[:1])[0] < BULK


def test_sharp_cylinder_follows_the_corner_chamfer():
    X, Y, Z = _grid()
    sigma = CylindricalPore(X, Y, Z, wall_profile="sharp", corner_radius=5.0, **KW).get_conductivity_interpolator()
    solid = sigma.solid_conductivity
    # 1 A below the mouth the chamfer has widened the bore to about 24 A; 15 A deep it is 20 A again
    np.testing.assert_array_equal(sigma(np.array([[22.0, 0, 24.0], [22.0, 0, 10.0]])), [BULK, solid])


def test_unknown_wall_profile_is_rejected():
    X, Y, Z = _grid(5)
    with pytest.raises(ValueError):
        CylindricalPore(X, Y, Z, wall_profile="square", **KW)


def _config(tmp_path, **sim):
    simulation = dict(voltage=100.0, bulk_conductivity=11.2, grid_resolution=4.0, use_pdb2pqr=False,
                      use_vdw_radii=True, default_radius=1.5, membrane_conductivity=1e-7,
                      cleanup_temp_files=True)
    simulation.update(sim)
    return {
        "input": {"moving_pdb": str(tmp_path / "unused.pdb")},
        "pore_geometry": {"pore_type": "cylindrical", "pore_radius": 10.0, "membrane_thickness": 20.0,
                          "wall_profile": "sharp"},
        "simulation": simulation,
        "movement": {"z_start": 0.0, "z_end": 0.0, "z_step": 1.0},
        "output": {"output_prefix": str(tmp_path / "bench")},
        "box_dimensions": {"x": [-24.0, 24.0], "y": [-24.0, 24.0], "z": [-40.0, 40.0]},
    }


def test_config_validation_of_the_new_keys(tmp_path):
    pytest.importorskip("dolfinx")
    from sem.config import validate_config
    assert validate_config(_config(tmp_path), require_analyte=False)
    cone = _config(tmp_path)
    cone["pore_geometry"].update(pore_type="double_cone", outer_radius=20.0)
    assert not validate_config(cone, require_analyte=False)
    assert not validate_config(_config(tmp_path, petsc_options=["ksp_rtol", 1e-6]), require_analyte=False)
    assert not validate_config(_config(tmp_path, petsc_options={"ksp_rtol": [1e-6]}), require_analyte=False)
    assert validate_config(_config(tmp_path, petsc_options={"ksp_type": "cg", "ksp_rtol": 1e-6}),
                           require_analyte=False)


def _cpu_open_pore(config):
    from sem.cli import create_sem_from_config
    sem, _ = create_sem_from_config(config, prepare_analyte=False, gmsh_center_mode_override="origin")
    return sem, sem.calculate_open_pore_current()


def test_cpu_solve_reports_mesh_iterations_and_options(tmp_path):
    pytest.importorskip("dolfinx")
    loose, i_loose = _cpu_open_pore(_config(tmp_path, petsc_options={"ksp_type": "cg", "ksp_rtol": 1e-4}))
    tight, i_tight = _cpu_open_pore(_config(tmp_path, petsc_options={"ksp_type": "cg", "ksp_rtol": 1e-12}))
    assert loose.petsc_options["ksp_type"] == "cg" and loose.petsc_options["pc_type"] == "hypre"
    (it_loose, reason_loose), (it_tight, reason_tight) = loose.ksp_history[-1], tight.ksp_history[-1]
    assert reason_loose > 0 and reason_tight > 0
    assert 0 < it_loose < it_tight                       # the tolerance reached the solver
    assert np.isfinite(i_loose) and i_tight > 0
    # 12 x 12 x 20 cells of 4 A, six tetrahedra each
    assert (tight.mesh_num_vertices, tight.mesh_num_cells) == (13 * 13 * 21, 6 * 12 * 12 * 20)
    summary = tight.solver_summary(mode="test")
    saved = json.loads((tmp_path / "bench_cpu_summary.json").read_text())
    assert saved["mesh_vertices"] == summary["mesh_vertices"] == 13 * 13 * 21
    assert saved["ksp_not_converged"] == 0 and saved["peak_rss_gb_max_rank"] > 0


def test_gpu_and_cpu_agree_for_the_sharp_cylinder(tmp_path):
    pytest.importorskip("dolfinx")
    torch = pytest.importorskip("torch")
    from sem.gpu_solver import GPUSolver
    config = _config(tmp_path)
    _, i_cpu = _cpu_open_pore(config)
    # the flux is the number the FEM backend reports: equal to solver tolerance
    gpu = GPUSolver(config, device="cpu", prepare_analyte=False, current="flux")
    assert (gpu.current, gpu.dtype, gpu.iters) == ("flux", torch.float64, 14)
    assert gpu.open_residual < 1e-10 and gpu.timing["open_residual"] == gpu.open_residual
    assert gpu.open_current == pytest.approx(i_cpu, rel=1e-7)
    few = GPUSolver(config, device="cpu", prepare_analyte=False, open_iters=3, current="flux")
    assert few.open_iters == 3 and few.open_residual > gpu.open_residual
    # the default is the power current: the same open-pore solve, a different estimate of its current
    power = GPUSolver(config, device="cpu", prepare_analyte=False)
    assert (power.current, power.dtype, power.iters) == ("power", torch.float32, 8)
    assert power.open_residual == pytest.approx(gpu.open_residual)
    # 9.1e-4 apart on this 4 A grid; the gap shrinks with the grid (3e-7 at 1 A for eGFP in an 8 nm pore)
    assert power.open_current == pytest.approx(i_cpu, rel=2e-3)
    assert power.open_current != pytest.approx(gpu.open_current, rel=1e-6)


def test_relative_residual_of_the_multigrid_cg():
    torch = pytest.importorskip("torch")
    pytest.importorskip("dolfinx")
    from sem import gpu_solver as gs
    grid = gs.BoxGrid((12, 12, 16), (2.0, 2.0, 2.0), (-12.0, -12.0, -16.0))
    offs = [gs.kuhn_centroid(p) for p in gs.KUHN]
    pores = []
    for o in offs:
        P = grid.points(o)
        solid = (np.abs(P[:, 2]) < 6) & (np.hypot(P[:, 0], P[:, 1]) > 5)
        pores.append(np.where(solid, 1e-7, 1.12))
    sig = torch.as_tensor(np.stack(pores), dtype=torch.float64).reshape(1, 6, *grid.n)
    L = gs.fem_level(sig, grid.h)
    levels, factors = gs.setup_hierarchy(L)
    b = gs.rhs(L, 0.1)
    x0 = torch.zeros_like(b)
    assert float(gs.relative_residual(L, b, x0)[0]) == pytest.approx(1.0)
    r = [float(gs.relative_residual(L, b, gs.pcg(levels, factors, b, x0, k)[0])[0]) for k in (2, 8, 30)]
    assert r[0] > r[1] > r[2] and r[2] < 1e-10
