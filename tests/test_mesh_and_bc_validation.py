import os
import sys
from pathlib import Path
import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.materials import validate_material_properties, get_stiffness_matrix, DENTIN_DEFAULTS
from src.solver import (
    compute_boundary_tolerance,
    select_z_boundary_nodes,
    compute_uniform_traction_pa,
)
from src.geometry import inspect_mesh_quality


def test_material_property_validation_rejects_nonphysical_values():
    valid = validate_material_properties(DENTIN_DEFAULTS)
    assert valid["youngs_modulus"] == pytest.approx(1.8e10)
    lam, mu = get_stiffness_matrix(1.8e10, 0.31)
    assert lam > 0 and mu > 0

    with pytest.raises(ValueError):
        validate_material_properties({"youngs_modulus": -1.0, "poissons_ratio": 0.31, "density": 2140})
    with pytest.raises(ValueError):
        validate_material_properties({"youngs_modulus": 1.8e10, "poissons_ratio": 0.5, "density": 2140})
    with pytest.raises(ValueError):
        validate_material_properties({"youngs_modulus": 1.8e10, "poissons_ratio": 0.31, "density": 0.0})


def test_scale_invariant_boundary_condition_selection_in_si_meters():
    # 10mm tooth in SI meters: z in [0.0, 0.010]
    coords = np.array([
        [0.0, 0.0, 0.0],
        [0.01, 0.0, 0.0],
        [0.0, 0.0, 0.0005],   # 0.5 mm above bottom — must NOT be captured by bottom BC
        [0.0, 0.0, 0.0095],   # 0.5 mm below top — must NOT be captured by top BC
        [0.0, 0.0, 0.010],
        [0.01, 0.01, 0.010],
    ])
    bc = select_z_boundary_nodes(coords, rel_tol=1e-3)
    assert bc["tol"] == pytest.approx(1e-5)
    assert list(bc["bottom_indices"]) == [0, 1]
    assert list(bc["top_indices"]) == [4, 5]

    with pytest.raises(ValueError):
        compute_boundary_tolerance(1.0, 1.0)


def test_uniform_traction_calculation_and_guards():
    assert compute_uniform_traction_pa(500.0, 1e-4) == pytest.approx(-5e6)
    with pytest.raises(ValueError):
        compute_uniform_traction_pa(0.0, 1e-4)
    with pytest.raises(ValueError):
        compute_uniform_traction_pa(500.0, 0.0)


def test_inspect_sample_stl_meshes_detects_non_si_scale():
    stl_path = REPO_ROOT / "molar_block_01.stl"
    if not stl_path.exists():
        pytest.skip("molar_block_01.stl not present")
    report = inspect_mesh_quality(str(stl_path))
    assert report["num_points"] > 100
    assert report["cell_counts"].get("triangle", 0) > 100
    assert report["unit_warning"] is not None  # span ~2.55 exceeds 0.10 m SI tooth scale
