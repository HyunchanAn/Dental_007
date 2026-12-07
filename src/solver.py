# Note: This code is designed to run in a FEniCSx environment (WSL2/Linux/Docker)
# Windows native support for dolfinx is limited.

import numpy as np

try:
    from src.materials import validate_material_properties
except ImportError:
    from materials import validate_material_properties

try:
    import dolfinx
    from dolfinx import fem, mesh, io, default_scalar_type
    from dolfinx.fem.petsc import LinearProblem
    import ufl
    from mpi4py import MPI
except ImportError:
    print(
        "Error: FEniCSx (dolfinx) not found. Please run this in a WSL2/Linux environment with dolfinx installed."
    )
    # Mocking for Windows environment enabling basic syntax checking without crashing
    dolfinx = None
    ufl = None


def compute_boundary_tolerance(z_min: float, z_max: float, rel_tol: float = 1e-3) -> float:
    """
    Compute scale-invariant Z-axis boundary selection tolerance.
    Avoids fixed absolute atol=1e-3 capturing 10% of a 10mm (0.01m) tooth in SI meters.
    """
    height = float(z_max) - float(z_min)
    if height <= 0.0:
        raise ValueError(f"Degenerate mesh Z-span: z_min={z_min}, z_max={z_max}")
    return max(1e-9, height * float(rel_tol))


def select_z_boundary_nodes(coords: np.ndarray, rel_tol: float = 1e-3) -> dict:
    """
    Identify bottom (fixed Dirichlet) and top (loaded Neumann) node indices along Z.
    """
    pts = np.asarray(coords, dtype=np.float64)
    if pts.ndim != 2 or pts.shape[0] == 0 or pts.shape[1] < 3:
        raise ValueError("coords must be a non-empty (N, 3) array.")
    z_vals = pts[:, 2]
    z_min = float(np.min(z_vals))
    z_max = float(np.max(z_vals))
    tol = compute_boundary_tolerance(z_min, z_max, rel_tol=rel_tol)
    bottom_idx = np.where(np.isclose(z_vals, z_min, atol=tol))[0]
    top_idx = np.where(np.isclose(z_vals, z_max, atol=tol))[0]
    if len(bottom_idx) == 0 or len(top_idx) == 0:
        raise ValueError("Failed to locate non-empty bottom/top boundary nodes.")
    return {
        "z_min": z_min,
        "z_max": z_max,
        "tol": tol,
        "bottom_indices": bottom_idx,
        "top_indices": top_idx,
    }


def compute_uniform_traction_pa(total_force_n: float = 500.0, loading_area_m2: float = 1e-4) -> float:
    """
    Compute uniform compressive Z-traction (Pa, negative downward) from force (N) and area (m^2).
    """
    if total_force_n <= 0.0:
        raise ValueError(f"total_force_n must be positive (got {total_force_n}).")
    if loading_area_m2 <= 0.0:
        raise ValueError(f"loading_area_m2 must be positive (got {loading_area_m2}).")
    return -float(total_force_n) / float(loading_area_m2)


def solve_dentin_mechanics(
    mesh_path,
    materials,
    output_path="results.xdmf",
    total_force_n: float = 500.0,
    loading_area_m2: float = 1e-4,
    boundary_rel_tol: float = 1e-3,
):
    """
    Solves the static linear elasticity problem for the dentin block.

    Args:
        mesh_path: Path to the .xdmf volume mesh
        materials: Dictionary containing material properties
        output_path: Path to save the solution
    """
    if dolfinx is None:
        raise RuntimeError("FEniCSx is required for the solver.")

    # 1. Read Mesh
    print(f"Reading mesh from {mesh_path}...")
    with io.XDMFFile(MPI.COMM_WORLD, mesh_path, "r") as xdmf:
        domain = xdmf.read_mesh(name="Grid")

    # 2. Define Function Space (Vector Element for displacement)
    V = fem.VectorFunctionSpace(domain, ("Lagrange", 1))

    # 3. Define Boundary Conditions (scale-invariant relative tolerance)
    coords = domain.geometry.x
    z_min = float(np.min(coords[:, 2]))
    z_max = float(np.max(coords[:, 2]))
    z_tol = compute_boundary_tolerance(z_min, z_max, rel_tol=boundary_rel_tol)

    # Bottom Fixed (Dirichlet BC)
    def bottom_boundary(x):
        return np.isclose(x[2], z_min, atol=z_tol)

    fdim = domain.topology.dim - 1
    bottom_facets = mesh.locate_entities_boundary(domain, fdim, bottom_boundary)
    if len(bottom_facets) == 0:
        raise ValueError(f"No bottom boundary facets found at z_min={z_min} (tol={z_tol}).")

    u_D = np.array([0, 0, 0], dtype=default_scalar_type)
    bc = fem.dirichletbc(u_D, fem.locate_dofs_topological(V, fdim, bottom_facets), V)

    # 4. Define Material Model (Variational Form)
    u = ufl.TrialFunction(V)
    v = ufl.TestFunction(V)

    validated = validate_material_properties(materials)
    E = validated["youngs_modulus"]
    nu = validated["poissons_ratio"]

    # Lame parameters for Isotropic base
    lambda_ = (E * nu) / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))

    # Strain and Stress
    def epsilon(u):
        return ufl.sym(ufl.grad(u))

    def sigma(u):
        return lambda_ * ufl.nabla_div(u) * ufl.Identity(len(u)) + 2 * mu * epsilon(u)

    # 5. Define Load (Neumann BC)
    boundaries = [(1, lambda x: np.isclose(x[2], z_max, atol=z_tol))]

    facet_indices, facet_markers = [], []
    for marker, locator in boundaries:
        facets = mesh.locate_entities_boundary(domain, fdim, locator)
        if len(facets) == 0:
            raise ValueError(f"No top loading facets found at z_max={z_max} (tol={z_tol}).")
        facet_indices.append(facets)
        facet_markers.append(np.full_like(facets, marker))

    facet_indices = np.hstack(facet_indices).astype(np.int32)
    facet_markers = np.hstack(facet_markers).astype(np.int32)
    sorted_facets = np.argsort(facet_indices)

    facet_tag = mesh.meshtags(
        domain, fdim, facet_indices[sorted_facets], facet_markers[sorted_facets]
    )

    ds = ufl.Measure("ds", domain=domain, subdomain_data=facet_tag)

    traction_z = compute_uniform_traction_pa(total_force_n, loading_area_m2)
    traction = ufl.Constant(domain, default_scalar_type((0, 0, traction_z)))

    # Total Potential Energy / Weak Form
    a = ufl.inner(sigma(u), epsilon(v)) * ufl.dx
    L = ufl.inner(traction, v) * ds(1)  # Apply load only on top (ID=1)

    # 6. Solve
    print("Solving linear elasticity problem...")
    problem = LinearProblem(
        a, L, bcs=[bc], petsc_options={"ksp_type": "preonly", "pc_type": "lu"}
    )
    uh = problem.solve()
    uh.name = "Displacement"

    # 7. Post-processing: Compute Von Mises Stress
    print("Computing Von Mises stress...")
    s = sigma(uh) - (1.0 / 3) * ufl.tr(sigma(uh)) * ufl.Identity(len(uh))
    von_Mises = ufl.sqrt(3.0 / 2 * ufl.inner(s, s))

    # Project Von Mises stress to a scalar space
    W = fem.FunctionSpace(domain, ("Lagrange", 1))
    stress_expr = fem.Expression(von_Mises, W.element.interpolation_points())
    stress_h = fem.Function(W)
    stress_h.interpolate(stress_expr)
    stress_h.name = "VonMisesStress"

    # 8. Save Results
    print(f"Saving results to {output_path}...")
    with io.XDMFFile(domain.comm, output_path, "w") as xdmf:
        xdmf.write_mesh(domain)
        xdmf.write_function(uh)
        xdmf.write_function(stress_h)

    return output_path
