"""Reproduce every table and principal figure of Adisa & Cuomo (2026)."""

from __future__ import annotations

from pathlib import Path
from typing import Sequence

import numpy as np

from .analysis import run_paper_analysis, save_result_tables
from .plotting import (
    plot_certification_summary,
    plot_class_energies,
    plot_class_probabilities,
    plot_flux_lattice,
    plot_probability_diagnostics,
    plot_reconstruction,
)


def reproduce_paper_results(
    output_dir: str | Path,
    *,
    beta_values: Sequence[float] = (0.0, 0.25, 0.5, 0.75, 1.0),
    selected_beta: float = 0.75,
    shots: int = 4096,
    seed: int = 2026,
) -> dict[str, object]:
    """Regenerate every table and principal figure for Adisa & Cuomo (2026)."""

    import matplotlib.pyplot as plt

    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    results = run_paper_analysis(beta_values, selected_beta, shots, seed)
    save_result_tables(results, output / "tables")

    figures: list[tuple[str, object]] = []
    fig, ax = plt.subplots(figsize=(9, 4.8))
    plot_certification_summary(results["operators"]["summary"], ax=ax)
    figures.append(("operator_certification", fig))

    classes = results["classes"]
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    sampled_at_beta = classes["sampled_classes"].loc[
        np.isclose(classes["sampled_classes"]["beta"], selected_beta)
    ]
    plot_class_probabilities(
        classes["exact_classes"],
        classes["circuit_classes"],
        selected_beta,
        sampled_classes=sampled_at_beta,
        ax=ax,
    )
    figures.append((f"class_probabilities_beta_{selected_beta:g}", fig))

    fig, ax = plt.subplots(figsize=(6.5, 4.3))
    plot_probability_diagnostics(classes["probability_diagnostics"], ax=ax)
    figures.append(("class_weight_diagnostics", fig))

    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    plot_class_energies(
        classes["exact_classes"],
        classes["exact_class_energies"],
        selected_beta,
        sampled=classes["sampled_class_energies"],
        ax=ax,
    )
    figures.append((f"class_energies_beta_{selected_beta:g}", fig))

    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    plot_reconstruction(classes["reconstruction"], ax=ax)
    figures.append(("energy_reconstruction", fig))

    representative_rows = classes["exact_classes"].loc[
        np.isclose(classes["exact_classes"]["beta"], selected_beta)
    ].sort_values("class_id")
    fig, axes = plt.subplots(1, len(representative_rows), figsize=(12, 2.8))
    for ax, row in zip(np.atleast_1d(axes), representative_rows.itertuples()):
        plot_flux_lattice(
            classes["spec"],
            row.representative_bond_signs,
            ax=ax,
            title=f"C{row.class_id}: {row.flux_label}",
        )
    fig.suptitle("One bond-sign representative per flux class", y=1.04)
    figures.append(("flux_class_representatives", fig))

    figure_dir = output / "figures"
    figure_dir.mkdir(exist_ok=True)
    for name, figure in figures:
        figure.tight_layout()
        figure.savefig(figure_dir / f"{name}.png", dpi=220, bbox_inches="tight")
        figure.savefig(figure_dir / f"{name}.pdf", bbox_inches="tight")
        plt.close(figure)
    return results
