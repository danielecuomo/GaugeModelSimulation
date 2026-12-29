"""Publication-oriented plots with plain labels for Adisa & Cuomo (2026)."""

from __future__ import annotations

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ..topology import RectangularLattice


def _rows_by_class(table, beta, class_ids):
    """Rows of ``table`` in the order of ``class_ids``; NaN for a class without a row (no shots).

    A table with several beta values is reduced to the rows at ``beta``.
    """

    if "beta" in table:
        table = table.loc[np.isclose(table["beta"], beta)]
        if table.empty:
            raise ValueError(f"The table has no rows at beta={beta:g}.")
    return table.set_index("class_id").reindex(class_ids)


def plot_class_probabilities(
    exact_classes,
    circuit_classes,
    beta: float,
    sampled_classes=None,
    ax=None,
):
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(7.5, 4.5))
    exact = exact_classes.loc[np.isclose(exact_classes["beta"], beta)].sort_values("class_id")
    circuit = _rows_by_class(circuit_classes, beta, exact["class_id"])
    positions = np.arange(len(exact))
    width = 0.27
    ax.bar(
        positions - width,
        exact["multiplicity_weight"],
        width,
        label="uniform branches",
    )
    ax.bar(
        positions,
        exact["annealed_class_weight"],
        width,
        label="ideal Gibbs classes",
    )
    ax.bar(
        positions + width,
        circuit["probability"].fillna(0.0),
        width,
        label="implemented circuit",
    )
    if sampled_classes is not None:
        sampled = _rows_by_class(sampled_classes, beta, exact["class_id"])
        ax.errorbar(
            positions + width,
            sampled["probability"].fillna(0.0),
            yerr=sampled.get("probability_stderr"),
            fmt="ko",
            markersize=4,
            label="finite shots",
        )
    ax.set_xticks(
        positions,
        [f"C{row.class_id}: {row.flux_label}" for row in exact.itertuples()],
    )
    ax.set_ylabel("Probability")
    ax.set_title(rf"Gauge-class probabilities at $\beta={beta:g}$")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=8)
    return ax


def plot_probability_diagnostics(diagnostics, ax=None):
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(6.5, 4.3))
    data = diagnostics.sort_values("beta")
    ax.plot(
        data["beta"],
        data["total_variation_to_annealed"],
        "o-",
        label="distance to ideal Gibbs classes",
    )
    ax.plot(
        data["beta"],
        data["total_variation_to_uniform"],
        "s--",
        label="distance to uniform classes",
    )
    ax.set_xlabel(r"Inverse temperature $\beta$")
    ax.set_ylabel("Total-variation distance")
    ax.set_title("Which class-weight model fits the circuit?")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
    return ax


def plot_certification_summary(summary, ax=None):
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(8.5, 4.5))
    data = summary.copy()
    positions = np.arange(len(data))
    width = 0.24
    ax.bar(
        positions - width,
        data["mean_state_trace_distance"],
        width,
        label="mean state error",
    )
    ax.bar(
        positions,
        data["total_variation_to_intended_Gibbs"],
        width,
        label="branch-weight error",
    )
    ax.bar(
        positions + width,
        data["relative_alpha_spread"],
        width,
        label="prefactor spread",
    )
    ax.set_xticks(positions, data["label"], rotation=20, ha="right")
    ax.set_ylabel("Error (smaller is better)")
    ax.set_title("Does the implemented record behave like one static Hamiltonian?")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=8)
    return ax


def plot_class_energies(exact_classes, circuit_energies, beta: float, sampled=None, ax=None):
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(7.5, 4.5))
    exact = exact_classes.loc[np.isclose(exact_classes["beta"], beta)].sort_values("class_id")
    circuit = _rows_by_class(circuit_energies, beta, exact["class_id"])
    positions = np.arange(len(exact))
    width = 0.3
    ax.bar(positions - width / 2, exact["thermal_energy"], width, label="exact class Gibbs")
    ax.bar(positions + width / 2, circuit["energy_estimate"], width, label="implemented circuit")
    if sampled is not None:
        sampled = _rows_by_class(sampled, beta, exact["class_id"])
        ax.errorbar(
            positions + width / 2,
            sampled["energy_estimate"],
            yerr=sampled["energy_stderr"],
            fmt="ko",
            markersize=4,
            label="finite shots",
        )
    ax.set_xticks(
        positions,
        [f"C{row.class_id}: {row.flux_label}" for row in exact.itertuples()],
    )
    ax.set_ylabel("Energy")
    ax.set_title(rf"Class-conditioned energy at $\beta={beta:g}$")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=8)
    return ax


def plot_reconstruction(reconstruction, ax=None):
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(7.5, 4.8))
    for estimator, group in reconstruction.groupby("estimator", sort=False):
        group = group.sort_values("beta")
        ax.plot(group["beta"], group["energy"], marker="o", label=estimator)
    ax.set_xlabel(r"Inverse temperature $\beta$")
    ax.set_ylabel("Energy")
    ax.set_title("The same class data can answer different questions")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
    return ax


def _vertex_positions(lattice):
    """Grid positions of a rectangular lattice; for a graph, positions with bonds of length ~1.

    A graph is drawn so that the distances follow its shortest paths, with weights
    1 / distance^2: multidimensional scaling, then stress majorization.
    """

    if isinstance(lattice, RectangularLattice):
        rows, cols = lattice.rows, lattice.cols
        return {
            row * cols + col: (col, rows - 1 - row)
            for row in range(rows)
            for col in range(cols)
        }
    size = lattice.num_vertices
    adjacency = np.zeros((size, size))
    for u, v in lattice.edges:
        adjacency[u, v] = adjacency[v, u] = 1.0
    distances = shortest_path(adjacency, unweighted=True)
    centre = np.eye(size) - 1.0 / size
    values, vectors = np.linalg.eigh(-0.5 * centre @ distances**2 @ centre)
    points = np.random.default_rng(0).normal(scale=1e-3, size=(size, 2))  # avoids overlaps
    points[:, : min(size, 2)] += vectors[:, -2:] * np.sqrt(np.maximum(values[-2:], 0.0))

    def laplacian(weights):
        return np.diag(weights.sum(axis=1)) - weights

    def inverse(array):
        return np.divide(1.0, array, out=np.zeros_like(array), where=array > 0)

    solve = np.linalg.pinv(laplacian(inverse(distances) ** 2))
    for _ in range(300):
        lengths = np.linalg.norm(points[:, None] - points[None, :], axis=2)
        points = solve @ laplacian(inverse(distances) * inverse(lengths)) @ points
    return {vertex: tuple(point) for vertex, point in enumerate(points)}


def plot_flux_lattice(spec, bond_signs, ax=None, title=None):
    """Draw the bond signs on the lattice; the title names the flux class."""

    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(5, 3.5))
    positions = _vertex_positions(spec.lattice)
    for (u, v), sign in zip(spec.lattice.edges, bond_signs):
        ax.plot(
            [positions[u][0], positions[v][0]],
            [positions[u][1], positions[v][1]],
            color="#2F6BFF" if sign == 1 else "#D62728",
            linewidth=3,
            linestyle="-" if sign == 1 else "--",
        )
        midpoint = (
            (positions[u][0] + positions[v][0]) / 2,
            (positions[u][1] + positions[v][1]) / 2,
        )
        ax.text(
            *midpoint,
            "+" if sign == 1 else "-",
            ha="center",
            va="center",
            backgroundcolor="white",
        )
    for vertex, (x, y) in positions.items():
        ax.scatter(x, y, s=380, color="white", edgecolor="black", zorder=3)
        ax.text(x, y, str(vertex), ha="center", va="center", zorder=4)
    fluxes = spec.lattice.cycle_fluxes(bond_signs)
    ax.set_title(title or f"Flux class {spec.lattice.format_fluxes(fluxes)}")
    x_values, y_values = zip(*positions.values())
    ax.set_xlim(min(x_values) - 0.45, max(x_values) + 0.45)
    ax.set_ylim(min(y_values) - 0.45, max(y_values) + 0.45)
    ax.set_aspect("equal")
    ax.axis("off")
    return ax


__all__ = [
    "plot_certification_summary",
    "plot_class_energies",
    "plot_class_probabilities",
    "plot_flux_lattice",
    "plot_probability_diagnostics",
    "plot_reconstruction",
]
