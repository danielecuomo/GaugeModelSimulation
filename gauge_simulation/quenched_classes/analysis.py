"""High-level studies for Adisa & Cuomo (2026, arXiv:2610.38707).

The public functions in this module deliberately return ordinary pandas
tables.  This keeps the scientific steps visible and makes every result easy
to export to CSV or plot without hidden notebook state.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import expm

from ..backends import (
    exact_conditioned_energies,
    exact_probability_dict,
    probability_diagnostics,
    probability_sweep,
    sampled_class_probabilities,
    sampled_conditioned_energies,
)
from ..circuits import build_tfim_circuit, circuit_resource_row
from ..circuits.primitive import ite_angle
from ..models import TFIMSpec, pauli_term_matrix
from .operational import (
    all_one_step_kraus,
    certify_kraus_map,
    elementary_kraus,
    extract_all_coherent_kraus,
    operational_gauge_covariance_report,
    persistent_trajectory_kraus,
)
from ..protocols import ITEProtocol, check_beta
from ..thermodynamics import (
    check_beta_values,
    class_prior_from_random_bonds,
    exact_class_thermodynamics,
    reconstruction_table,
    within_class_invariance_report,
)


def resource_table() -> pd.DataFrame:
    """Compare qubit costs of the three supported circuit architectures."""

    rows = []
    for shape in ((2, 2), (2, 3)):
        spec = TFIMSpec.rectangular(*shape)
        choices = (
            ("coherent_reuse", 1, "purification"),
            ("coherent_reuse", 2, "purification"),
            ("fresh_trajectory", 2, "purification"),
            ("measure_reset_trajectory", 2, "purification"),
            ("fresh_trajectory", 2, "basis"),
        )
        for architecture, steps, input_mode in choices:
            basis_bits = (0,) * spec.num_system_qubits if input_mode == "basis" else None
            protocol = ITEProtocol(
                beta=0.75,
                steps=steps,
                angle_mapping="exact_kraus",
                architecture=architecture,
                input_mode=input_mode,
                basis_bits=basis_bits,
            )
            rows.append(circuit_resource_row(spec, protocol))
    return pd.DataFrame(rows)


def elementary_identity_report(spec: TFIMSpec, beta: float, steps: int = 1) -> pd.DataFrame:
    """Check each ancilla interaction against a single-term Gibbs factor."""

    rows = []
    for mapping in ("exact_kraus", "linear"):
        protocol = ITEProtocol(
            beta=beta,
            steps=steps,
            angle_mapping=mapping,
            architecture="fresh_trajectory",
            input_mode="zero",
        )
        for term in spec.terms:
            pauli = pauli_term_matrix(term.kind, term.sites, spec.num_system_qubits)
            for sign in (1, -1):
                kraus = elementary_kraus(spec, term.index, sign, protocol)
                target = expm(
                    -beta * sign * term.signed_coefficient * pauli / (2 * steps)
                )
                scalar = np.vdot(target, kraus) / np.vdot(target, target)
                relative_error = float(
                    np.linalg.norm(kraus - scalar * target, "fro")
                    / np.linalg.norm(kraus, "fro")
                )
                rows.append(
                    {
                        "mapping": mapping,
                        "term_index": term.index,
                        "term_kind": term.kind,
                        "sites": term.sites,
                        "measured_sign": sign,
                        "circuit_angle": ite_angle(
                            beta, steps, term.signed_coefficient, mapping
                        ),
                        "relative_error_after_scalar": relative_error,
                    }
                )
    return pd.DataFrame(rows)


def operator_certification_study(beta: float = 0.75) -> dict:
    """Certify the branch operators on a 2x2 lattice.

    The small lattice is intentional.  It is large enough to contain a loop,
    but still small enough to extract every conditional operator exactly.
    """

    spec = TFIMSpec.rectangular(2, 2)
    studies: list[dict] = []

    for mapping, label in (
        ("exact_kraus", "one step, exact angle"),
        ("linear", "one step, linear angle"),
    ):
        studies.append(
            certify_kraus_map(
                spec,
                beta,
                all_one_step_kraus(spec, beta, mapping),
                label=label,
            )
        )

    coherent = certify_kraus_map(
        spec,
        beta,
        extract_all_coherent_kraus(spec, beta, steps=2),
        label="two steps, coherent reuse",
    )
    studies.append(coherent)

    persistent = certify_kraus_map(
        spec,
        beta,
        persistent_trajectory_kraus(spec, beta, steps=2),
        label="two steps, persistent fresh records",
        require_complete=False,
    )
    studies.append(persistent)

    summary = pd.concat([study["summary"] for study in studies], ignore_index=True)
    branches = pd.concat([study["branches"] for study in studies], ignore_index=True)
    covariance = operational_gauge_covariance_report(spec, studies[0])
    return {
        "spec": spec,
        "elementary": elementary_identity_report(spec, beta),
        "summary": summary,
        "branches": branches,
        "gauge_covariance": covariance,
        "certifications": studies,
    }


def _average_distributions(distributions: Sequence[Mapping[int, float]]) -> dict[int, float]:
    keys = sorted(set().union(*(distribution.keys() for distribution in distributions)))
    return {
        key: float(np.mean([distribution.get(key, 0.0) for distribution in distributions]))
        for key in keys
    }


def _total_variation(left: Mapping[int, float], right: Mapping[int, float]) -> float:
    keys = set(left) | set(right)
    return 0.5 * float(sum(abs(left.get(key, 0.0) - right.get(key, 0.0)) for key in keys))


def input_state_report(spec: TFIMSpec, beta: float) -> pd.DataFrame:
    """Compare purification, a complete basis average, and one zero input."""

    base = dict(
        beta=beta,
        steps=1,
        angle_mapping="exact_kraus",
        architecture="coherent_reuse",
    )
    purification = exact_probability_dict(
        build_tfim_circuit(spec, ITEProtocol(**base, input_mode="purification"))
    )
    basis_distributions = []
    for bits in product((0, 1), repeat=spec.num_system_qubits):
        protocol = ITEProtocol(**base, input_mode="basis", basis_bits=bits)
        basis_distributions.append(exact_probability_dict(build_tfim_circuit(spec, protocol)))
    basis_average = _average_distributions(basis_distributions)
    zero = exact_probability_dict(
        build_tfim_circuit(spec, ITEProtocol(**base, input_mode="zero"))
    )
    return pd.DataFrame(
        [
            {
                "input_method": "purification",
                "extra_reference_qubits": spec.num_system_qubits,
                "number_of_basis_circuits": 0,
                "distance_to_purification": 0.0,
            },
            {
                "input_method": "complete basis average",
                "extra_reference_qubits": 0,
                "number_of_basis_circuits": 2**spec.num_system_qubits,
                "distance_to_purification": _total_variation(
                    basis_average, purification
                ),
            },
            {
                "input_method": "single all-zero state",
                "extra_reference_qubits": 0,
                "number_of_basis_circuits": 1,
                "distance_to_purification": _total_variation(zero, purification),
            },
        ]
    )


def class_study(
    beta_values: Sequence[float] = (0.0, 0.25, 0.5, 0.75, 1.0),
    selected_beta: float = 0.75,
    shots: int = 4096,
    seed: int = 2026,
) -> dict:
    """Run the paper-facing 2x3 gauge-class and energy study."""

    beta_values = tuple(check_beta_values(beta_values, unique=True).tolist())
    selected_beta = check_beta(selected_beta, "selected_beta")
    if not any(np.isclose(selected_beta, value) for value in beta_values):
        beta_values = tuple(sorted((*beta_values, selected_beta)))
    spec = TFIMSpec.rectangular(2, 3)
    exact = exact_class_thermodynamics(spec, beta_values)
    sweep = probability_sweep(spec, beta_values, return_branches=True)
    comparison, diagnostics = probability_diagnostics(exact, sweep["classes"])
    sampled_classes = sampled_class_probabilities(sweep["classes"], shots, seed)

    protocol = ITEProtocol(
        beta=selected_beta,
        steps=1,
        angle_mapping="exact_kraus",
        architecture="coherent_reuse",
        input_mode="purification",
    )
    conditioned = exact_conditioned_energies(build_tfim_circuit(spec, protocol))
    sampled_energy = sampled_conditioned_energies(conditioned, shots=shots, seed=seed)
    quenched = class_prior_from_random_bonds(spec, p_negative=0.5)
    reconstruction = reconstruction_table(exact, sweep["classes"], quenched)
    invariance = within_class_invariance_report(spec, selected_beta)

    return {
        "spec": spec,
        "exact_classes": exact,
        "circuit_branches": sweep["branches"],
        "circuit_classes": sweep["classes"],
        "probability_comparison": comparison,
        "probability_diagnostics": diagnostics,
        "sampled_classes": sampled_classes,
        "exact_class_energies": conditioned["class_energies"],
        "sampled_class_energies": sampled_energy["class_energies"],
        "energy_closure": pd.DataFrame(
            [
                {
                    "beta": selected_beta,
                    "direct_unconditioned_energy": conditioned[
                        "direct_unconditioned_energy"
                    ],
                    "class_reconstructed_energy": conditioned[
                        "class_reconstructed_energy"
                    ],
                    "absolute_closure_error": conditioned[
                        "absolute_closure_error"
                    ],
                }
            ]
        ),
        "quenched_prior": quenched,
        "reconstruction": reconstruction,
        "within_class_invariance": invariance,
    }


def run_paper_analysis(
    beta_values: Sequence[float] = (0.0, 0.25, 0.5, 0.75, 1.0),
    selected_beta: float = 0.75,
    shots: int = 4096,
    seed: int = 2026,
) -> dict:
    """Run every numerical block used by the Adisa & Cuomo (2026) reproduction workflow."""

    beta_values = check_beta_values(beta_values, unique=True)  # before the long calculations
    operators = operator_certification_study(check_beta(selected_beta))
    classes = class_study(beta_values, selected_beta, shots, seed)
    return {
        "resources": resource_table(),
        "operators": operators,
        "classes": classes,
        "input_states": input_state_report(
            TFIMSpec.rectangular(2, 2), selected_beta
        ),
    }


def save_result_tables(results: dict, output_dir: str | Path) -> list[Path]:
    """Save the 17 flat result tables as CSV and return their paths."""

    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    tables = {
        "circuit_resources": results["resources"],
        "elementary_identity": results["operators"]["elementary"],
        "operator_certification": results["operators"]["summary"],
        "operator_branches": results["operators"]["branches"],
        "gauge_covariance": results["operators"]["gauge_covariance"],
        "input_state_check": results["input_states"],
        "exact_class_thermodynamics": results["classes"]["exact_classes"],
        "circuit_branch_probabilities": results["classes"]["circuit_branches"],
        "circuit_class_probabilities": results["classes"]["circuit_classes"],
        "probability_diagnostics": results["classes"]["probability_diagnostics"],
        "sampled_class_probabilities": results["classes"]["sampled_classes"],
        "exact_class_energies": results["classes"]["exact_class_energies"],
        "sampled_class_energies": results["classes"]["sampled_class_energies"],
        "energy_closure": results["classes"]["energy_closure"],
        "quenched_prior": results["classes"]["quenched_prior"],
        "reconstruction": results["classes"]["reconstruction"],
        "within_class_invariance": results["classes"]["within_class_invariance"],
    }
    paths = []
    for name, table in tables.items():
        path = output / f"{name}.csv"
        table.to_csv(path, index=False)
        paths.append(path)
    return paths


__all__ = [
    "class_study",
    "elementary_identity_report",
    "input_state_report",
    "operator_certification_study",
    "resource_table",
    "run_paper_analysis",
    "save_result_tables",
]
