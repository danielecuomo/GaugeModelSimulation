"""High-level workflows used by the command line and the notebooks."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from importlib import metadata
import json
import math
from pathlib import Path
import platform
import re
from typing import Any, Sequence

import numpy as np
import pandas as pd
from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator

from .backends import exact_class_probabilities, exact_conditioned_energies
from .circuit_io import circuit_statistics, save_circuit_set
from .circuits import add_final_measurements, build_tfim_circuit, circuit_resource_row
from .execution import CircuitExecution, decode_counts, run_aer_experiment
from .executors.base import (
    active_qubits,
    is_dynamic_circuit,
    two_qubit_gate_count,
    two_qubit_gate_counts,
)
from .experiments import ExperimentResult
from .models import TFIMSpec
from .paper import run_paper_analysis, save_result_tables
from .plotting import (
    plot_certification_summary,
    plot_class_energies,
    plot_class_probabilities,
    plot_flux_lattice,
    plot_probability_diagnostics,
    plot_reconstruction,
)
from .protocols import ITEProtocol
from .simulation import clean_ground_energy, clean_thermodynamics


@dataclass(frozen=True)
class RunArtifacts:
    """Paths and decoded data produced by :func:`save_experiment`."""

    output_dir: Path
    execution: CircuitExecution
    branches: pd.DataFrame
    classes: pd.DataFrame
    summary: dict[str, object]


def _package_version(name: str) -> str | None:
    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return None


def environment_report(backend_name: str | None = None) -> dict[str, object]:
    """Return the minimum software information needed to repeat a run."""

    return {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "backend": backend_name,
        "packages": {
            name: _package_version(name)
            for name in (
                "gauge_simulation",
                "numpy",
                "scipy",
                "pandas",
                "matplotlib",
                "qiskit",
                "qiskit-aer",
                "qiskit-ibm-runtime",
                "qiskit-ionq",
            )
        },
    }


def lattice_label(lattice: Any) -> str:
    """Short lattice label: ``lattice.label`` if defined, else ``"<rows>x<cols>"``."""

    label = getattr(lattice, "label", None)
    if label:
        return str(label)
    rows, cols = getattr(lattice, "rows", None), getattr(lattice, "cols", None)
    if rows is not None and cols is not None:
        return f"{rows}x{cols}"
    return f"graph-{lattice.num_vertices}"


def lattice_description(lattice: Any) -> dict[str, object]:
    """JSON description: ``lattice.describe()`` if defined, else the rectangular fields."""

    describe = getattr(lattice, "describe", None)
    if callable(describe):
        return dict(describe())
    return {
        "kind": "rectangular",
        "rows": lattice.rows,
        "cols": lattice.cols,
        "boundary": lattice.boundary,
    }


def bundle_description(bundle: Any) -> dict[str, object]:
    """Kind and physical placement of a circuit bundle (generic bundles: no layout)."""

    layout = getattr(bundle, "physical_layout", None)
    return {
        "kind": getattr(bundle, "kind", "generic"),
        "physical_layout": None if layout is None else [int(qubit) for qubit in layout],
        "layout_backend": getattr(bundle, "layout_backend", None),
    }


def _safe_label(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(text)).strip("_") or "lattice"


def experiment_config(execution: CircuitExecution) -> dict[str, object]:
    """Return a JSON-friendly description of an execution."""

    spec = execution.bundle.spec
    return {
        "model": "tfim",
        "lattice": {
            **lattice_description(spec.lattice),
            "label": lattice_label(spec.lattice),
            "edges": [list(edge) for edge in spec.lattice.edges],
        },
        "couplings": {
            "gamma": list(spec.gamma),
            "eta": list(spec.eta),
            "compiled_bond_signs": list(spec.compiled_bond_signs),
        },
        "protocol": asdict(execution.bundle.protocol),
        "bundle": bundle_description(execution.bundle),
        "measurement": {
            "basis": execution.basis,
            "shots": execution.shots,
            "seed": execution.seed,
        },
        "execution": {
            "provider": execution.provider,
            "backend": execution.backend_name,
            "job_id": execution.job_id,
        },
    }


def circuit_resources(circuit: QuantumCircuit, prefix: str) -> dict[str, object]:
    """Width, depth, two-qubit gates and dynamic flag of one circuit, prefixed."""

    return {
        f"{prefix}_qubits": int(circuit.num_qubits),
        f"{prefix}_active_qubits": len(active_qubits(circuit)),
        f"{prefix}_clbits": int(circuit.num_clbits),
        f"{prefix}_depth": int(circuit.depth() or 0),
        f"{prefix}_two_qubit_gates": two_qubit_gate_count(circuit),
        f"{prefix}_two_qubit_gate_counts": json.dumps(
            two_qubit_gate_counts(circuit), sort_keys=True
        ),
        f"{prefix}_dynamic": is_dynamic_circuit(circuit),
    }


def execution_resource_row(execution: CircuitExecution) -> dict[str, object]:
    """Resource summary computed from the circuits this execution actually used.

    Nothing is rebuilt: logical, measured and (if present) transpiled circuit
    statistics come from ``execution`` itself, so heavy-hex and random-basis
    executions report their true widths and gate counts.  The width columns
    (``total_circuit_qubits``, dense statevector size) describe the measured
    circuit that was executed; for random-basis inputs it is narrower than
    the logical purification circuit of ``execution.bundle``.
    """

    bundle = execution.bundle
    spec = bundle.spec
    lattice = spec.lattice
    protocol = bundle.protocol
    logical = execution.logical_circuit
    measured_metadata = execution.measured_circuit.metadata or {}
    width = int(execution.measured_circuit.num_qubits)
    row: dict[str, object] = {
        "lattice": lattice_label(lattice),
        "boundary": getattr(lattice, "boundary", None),
        "bundle_kind": getattr(bundle, "kind", "generic"),
        "system_qubits": spec.num_system_qubits,
        "bond_terms": spec.num_bond_terms,
        "field_terms": spec.num_system_qubits,
        "cycle_rank": lattice.cycle_rank,
        "gauge_classes": lattice.num_classes,
        "architecture": protocol.architecture,
        "steps": protocol.steps,
        "input_mode": protocol.input_mode,
        "input_strategy": execution.metadata.get("input_strategy", protocol.input_mode),
        "basis": execution.basis,
        "provider": execution.provider,
        "backend": execution.backend_name,
        "record_bits": bundle.layout.num_record_bits,
        "measured_system_bits": int(measured_metadata.get("num_system_bits", 0) or 0),
        "total_circuit_qubits": width,
        "dense_statevector_GiB": 16 * (2.0**width) / 2**30,
        "dense_statevector_log2_amplitudes": width,
    }
    row.update(circuit_resources(logical, "logical"))
    row.update(circuit_resources(execution.measured_circuit, "measured"))
    if execution.transpiled_circuit is not None:
        row.update(circuit_resources(execution.transpiled_circuit, "transpiled"))
    return row


def _write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True, default=str) + "\n",
        encoding="utf-8",
    )


def save_experiment(
    execution: CircuitExecution,
    output_root: str | Path = "runs",
    run_name: str | None = None,
    *,
    save_mpl: bool = True,
) -> RunArtifacts:
    """Save one execution as a self-contained, inspectable run directory."""

    if run_name is None:
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        spec = execution.bundle.spec
        protocol = execution.bundle.protocol
        beta_label = f"{protocol.beta:g}".replace(".", "p")
        run_name = (
            f"{stamp}_{_safe_label(lattice_label(spec.lattice))}_"
            f"{protocol.architecture}_s{protocol.steps}_beta{beta_label}"
        )
    output = Path(output_root) / run_name
    if output.exists():
        raise FileExistsError(f"Run directory already exists: {output}")
    output.mkdir(parents=True)

    decoded = decode_counts(execution.bundle, execution.counts)
    _write_json(output / "config.json", experiment_config(execution))
    _write_json(output / "environment.json", environment_report(execution.backend_name))
    _write_json(output / "counts.json", decoded["counts"])
    if execution.register_counts:
        _write_json(output / "register_counts.json", execution.register_counts)
    if execution.metadata:
        _write_json(output / "provider_metadata.json", execution.metadata)
    _write_json(output / "summary.json", decoded["summary"])

    decoded["branches"].to_csv(output / "branches.csv", index=False)
    decoded["classes"].to_csv(output / "classes.csv", index=False)
    pd.DataFrame([execution_resource_row(execution)]).to_csv(
        output / "resource_summary.csv",
        index=False,
    )

    circuits = {
        "logical_circuit": execution.logical_circuit,
        "measured_circuit": execution.measured_circuit,
    }
    if execution.transpiled_circuit is not None:
        circuits["transpiled_circuit"] = execution.transpiled_circuit
    diagram_paths = save_circuit_set(circuits, output, save_mpl=save_mpl)
    circuit_report = {
        name: {
            "statistics": circuit_statistics(circuit),
            "files": {key: str(value) for key, value in diagram_paths[name].items()},
        }
        for name, circuit in circuits.items()
    }
    _write_json(output / "circuits.json", circuit_report)

    return RunArtifacts(
        output_dir=output,
        execution=execution,
        branches=decoded["branches"],
        classes=decoded["classes"],
        summary=decoded["summary"],
    )


def save_experiment_result(
    result: ExperimentResult,
    output_root: str | Path = "runs",
    run_name: str | None = None,
    *,
    save_mpl: bool = True,
) -> RunArtifacts | dict[str, object]:
    """Save a high-level result, while keeping the default path write-free.

    A one-basis class/trajectory run retains the original flat run layout.
    Energy estimation contains two independently submitted circuits, so its
    Z- and X-basis provenance is stored in sibling subdirectories.
    """

    if len(result.executions) == 1:
        return save_experiment(
            next(iter(result.executions.values())),
            output_root=output_root,
            run_name=run_name,
            save_mpl=save_mpl,
        )

    if run_name is None:
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        protocol = result.bundle.protocol
        beta_label = f"{protocol.beta:g}".replace(".", "p")
        run_name = (
            f"{stamp}_{_safe_label(lattice_label(result.bundle.spec.lattice))}_"
            f"{protocol.architecture}_s{protocol.steps}_beta{beta_label}_energy"
        )
    output = Path(output_root) / run_name
    if output.exists():
        raise FileExistsError(f"Run directory already exists: {output}")
    output.mkdir(parents=True)
    basis_artifacts = {
        basis: save_experiment(
            execution,
            output_root=output,
            run_name=basis,
            save_mpl=save_mpl,
        )
        for basis, execution in result.executions.items()
    }
    class_energies = result.analysis.get("class_energies")
    if class_energies is not None:
        class_energies.to_csv(output / "class_energies.csv", index=False)
    for key in ("z_samples", "x_samples"):
        table = result.analysis.get(key)
        if table is not None:
            table.to_csv(output / f"{key}.csv", index=False)
    summary = {
        "observable": result.config.observable,
        "interpretation": result.interpretation,
        "warnings": list(result.warnings),
        "job_ids": result.job_ids,
        "backend_names": result.backend_names,
        "direct_unconditioned_energy": result.analysis.get(
            "direct_unconditioned_energy"
        ),
        "class_reconstructed_energy": result.analysis.get(
            "class_reconstructed_energy"
        ),
        "absolute_closure_error": result.analysis.get("absolute_closure_error"),
    }
    _write_json(output / "summary.json", summary)
    return {
        "output_dir": output,
        "basis_artifacts": basis_artifacts,
        "result": result,
        "summary": summary,
    }


def run_and_save(
    spec: TFIMSpec,
    protocol: ITEProtocol,
    *,
    basis: str = "ancilla",
    shots: int = 4096,
    seed: int | None = 2026,
    optimization_level: int = 0,
    output_root: str | Path = "runs",
    run_name: str | None = None,
    save_mpl: bool = True,
) -> RunArtifacts:
    """Build, execute, decode, and save one complete Aer experiment."""

    bundle = build_tfim_circuit(spec, protocol)
    execution = run_aer_experiment(
        bundle,
        basis=basis,
        shots=shots,
        seed=seed,
        optimization_level=optimization_level,
    )
    return save_experiment(
        execution,
        output_root=output_root,
        run_name=run_name,
        save_mpl=save_mpl,
    )


def inspect_architectures(
    spec: TFIMSpec,
    *,
    beta: float = 0.75,
    steps: int = 2,
    angle_mapping: str = "exact_kraus",
    input_mode: str = "purification",
    basis_bits: tuple[int, ...] | None = None,
    output_dir: str | Path = "artifacts/circuits",
    optimization_level: int = 0,
    save_mpl: bool = True,
) -> pd.DataFrame:
    """Save side-by-side logical, measured, and Aer-transpiled architectures."""

    backend = AerSimulator(method="matrix_product_state")
    rows = []
    for architecture in (
        "coherent_reuse",
        "fresh_trajectory",
        "measure_reset_trajectory",
    ):
        protocol = ITEProtocol(
            beta=beta,
            steps=steps,
            angle_mapping=angle_mapping,
            architecture=architecture,
            input_mode=input_mode,
            basis_bits=basis_bits,
        )
        bundle = build_tfim_circuit(spec, protocol)
        measured = add_final_measurements(bundle, basis="ancilla")
        compiled = transpile(measured, backend=backend, optimization_level=optimization_level)
        architecture_dir = Path(output_dir) / architecture
        save_circuit_set(
            {
                "logical_circuit": bundle.circuit,
                "measured_circuit": measured,
                "transpiled_for_aer": compiled,
            },
            architecture_dir,
            save_mpl=save_mpl,
        )
        rows.append(
            {
                **circuit_resource_row(spec, protocol),
                "logical_depth": bundle.circuit.depth(),
                "transpiled_depth": compiled.depth(),
                "transpiled_two_qubit_gates": sum(
                    count
                    for name, count in compiled.count_ops().items()
                    if name in {"cx", "cz", "ecr", "rzz", "swap"}
                ),
                "artifact_directory": str(architecture_dir),
            }
        )
    table = pd.DataFrame(rows)
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    table.to_csv(output / "architecture_resources.csv", index=False)
    return table


def quickstart_report(
    spec: TFIMSpec,
    protocol: ITEProtocol,
    beta_values: Sequence[float],
) -> dict[str, object]:
    """Return the simple energy summary that replaces the legacy driver."""

    thermodynamics = clean_thermodynamics(spec, beta_values)
    bundle = build_tfim_circuit(spec, protocol)
    probabilities = exact_class_probabilities(bundle)
    output: dict[str, object] = {
        "ground_energy": clean_ground_energy(spec),
        "clean_thermodynamics": thermodynamics,
        "class_probabilities": probabilities["classes"],
        "resources": pd.DataFrame([circuit_resource_row(spec, protocol)]),
    }
    if protocol.architecture != "measure_reset_trajectory":
        conditioned = exact_conditioned_energies(bundle)
        output["circuit_energy"] = conditioned["direct_unconditioned_energy"]
        output["class_reconstructed_energy"] = conditioned["class_reconstructed_energy"]
        output["energy_closure_error"] = conditioned["absolute_closure_error"]
    return output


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



# ------------------------------------------------------------- heavy-hex plans
def heavy_hex_patch(
    backend: Any,
    num_spins: int,
    *,
    calibration: bool = True,
    exclude: Sequence[int] = (),
    gamma: float = math.pi / 4,
    eta: float = math.pi / 4,
):
    """Embed a ``num_spins`` honeycomb patch on ``backend``; return ``(embedding, spec)``.

    With ``calibration`` the embedding is ranked by the backend's readout and
    two-qubit errors (:func:`heavy_hex.qubit_error_scores`); ``exclude``
    lists device qubits that may not be used.  Broken couplers and faulty
    qubits (:func:`heavy_hex.faulty_components`) are avoided either way.  The
    spec has uniform couplings ``gamma``/``eta`` and compiled bond signs +1.
    """

    from .heavy_hex import embed_honeycomb, qubit_error_scores

    errors = qubit_error_scores(backend) if calibration else None
    embedding = embed_honeycomb(
        backend, int(num_spins), qubit_error=errors, exclude=tuple(int(q) for q in exclude)
    )
    return embedding, embedding.spec(gamma=gamma, eta=eta)


def heavy_hex_bundle(
    embedding: Any,
    spec: TFIMSpec,
    beta: float,
    input_strategy: str = "measure_plus",
    basis_bits: Sequence[int] | None = None,
    *,
    gate_order: str = "pinned",
):
    """Call :func:`heavy_hex.build_heavy_hex_bundle`; ``basis_bits`` only for ``"basis"``.

    ``"measure_plus"`` (default) prepares the maximally mixed input with
    mid-circuit measurements; ``"zero"`` and ``"basis"`` give a static
    circuit (unless an ancilla is reused) and, by gauge covariance, the same
    gauge-invariant observables. ``gate_order`` is ``"pinned"`` (default) or
    ``"compact"``: the same gates and instrument, with or without the order and
    barriers that keep prepared ancillas from waiting under either schedule.
    """

    from .heavy_hex import build_heavy_hex_bundle

    if input_strategy != "basis":
        if basis_bits is not None:
            raise ValueError("basis_bits is only used with input 'basis'.")
        return build_heavy_hex_bundle(
            embedding, spec, beta, input_strategy=input_strategy, gate_order=gate_order
        )
    if basis_bits is None or len(basis_bits) != embedding.num_spins:
        raise ValueError(f"input 'basis' needs basis_bits with {embedding.num_spins} bits.")
    return build_heavy_hex_bundle(
        embedding,
        spec,
        beta,
        input_strategy=input_strategy,
        basis_bits=tuple(int(bit) for bit in basis_bits),
        gate_order=gate_order,
    )


#: Per-term columns of :func:`planted.per_term_predictions` kept in predictions.json.
_PREDICTION_COLUMNS = (
    "term",
    "kind",
    "sites",
    "signed_coefficient",
    "basis",
    "correlator",
    "expected",
    "variance",
    "energy_contribution",
)


def planted_predictions(
    spec: TFIMSpec, beta: float, angle_mapping: str = "exact_kraus"
) -> dict[str, object]:
    """Exact one-step planted predictions (energy, cycle fluxes, per-term values).

    Valid for one-step circuits with a maximally mixed input (purification,
    measure_plus) and, by gauge covariance, for basis/zero inputs: every
    quantity listed is gauge invariant.  Fluxes are ordered as
    ``spec.lattice.cycle_basis`` (bond indices).
    """

    from .planted import cycle_flux_expectations, native_energy, per_term_predictions

    table = per_term_predictions(spec, beta, angle_mapping)
    fluxes = cycle_flux_expectations(spec, beta, angle_mapping)
    return {
        "model": "planted one-step model (exact)",
        "beta": float(beta),
        "angle_mapping": angle_mapping,
        "energy": float(native_energy(spec, beta, angle_mapping)),
        "cycle_fluxes": [
            {"cycle": index, "bonds": [int(bond) for bond in cycle], "expected": float(value)}
            for index, (cycle, value) in enumerate(zip(spec.lattice.cycle_basis, fluxes))
        ],
        "per_term": json.loads(table[list(_PREDICTION_COLUMNS)].to_json(orient="records")),
        "note": "gauge-invariant expectations; valid for measure_plus, purification, zero "
        "and basis inputs of the one-step circuit",
    }


__all__ = [
    "RunArtifacts",
    "bundle_description",
    "circuit_resources",
    "environment_report",
    "execution_resource_row",
    "experiment_config",
    "heavy_hex_bundle",
    "heavy_hex_patch",
    "inspect_architectures",
    "lattice_description",
    "lattice_label",
    "planted_predictions",
    "quickstart_report",
    "reproduce_paper_results",
    "run_and_save",
    "save_experiment",
    "save_experiment_result",
]
