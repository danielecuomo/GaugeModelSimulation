"""Aer execution helpers that preserve every measured branch."""

from __future__ import annotations

import warnings
from math import sqrt
from typing import Mapping, Sequence

import numpy as np
import pandas as pd
from qiskit import QuantumCircuit, transpile
from qiskit.circuit import ControlFlowOp
from qiskit_aer import AerSimulator
from scipy.sparse import SparseEfficiencyWarning

from ..branches import record_from_bits
from ..circuits import CircuitBundle, add_final_measurements, build_tfim_circuit
from ..models import TFIMSpec
from ..protocols import ITEProtocol


MPS_CHOP_THRESHOLD = 1e-30


def default_simulator(num_qubits: int | None = None) -> AerSimulator:
    """Noiseless Aer simulator used by every helper here that gets no ``backend``.

    Matrix-product-state method with ``chop_threshold=1e-30``. Aer's default
    MPS ``chop_threshold`` (1e-8) zeroes small values while the MPS is updated
    and biases exact probabilities of wider circuits: the generic one-step
    energy of a 4-cycle at beta = 2 is off by -2.6e-6, of a hexagon at
    beta = 1.5 by -1.5e-3 (``tests/test_aer_backend.py``). The MPS truncation
    threshold made no difference in the same checks. ``num_qubits`` above the
    advertised limit (63) raises it, for wide heavy-hex circuits; the MPS
    method itself has no such limit.
    """

    options = {"method": "matrix_product_state", "chop_threshold": MPS_CHOP_THRESHOLD}
    simulator = AerSimulator(**options)
    if num_qubits is not None and int(num_qubits) > simulator.num_qubits:
        simulator = AerSimulator(**options, n_qubits=int(num_qubits))
    return simulator


def _without_terminal_record_measurements(bundle: CircuitBundle) -> QuantumCircuit | None:
    """The bundle circuit minus its in-circuit record measurements, if they are terminal.

    Returns ``None`` unless the circuit has no reset or control flow, every
    measurement is the last operation on its qubit, and record bit ``j`` is
    written exactly once, from ``layout.record_qubits[j]`` (static heavy-hex
    bundles: ``"zero"``/``"basis"`` input, no reused ancilla). Dropping such
    measurements leaves the Born law of the measured qubits unchanged.
    """

    circuit = bundle.circuit
    measured: set[int] = set()
    writes: dict[int, int] = {}
    kept = circuit.copy_empty_like()
    for instruction in circuit.data:
        operation = instruction.operation
        if operation.name == "barrier":
            kept.append(instruction)
            continue
        if operation.name == "reset" or isinstance(operation, ControlFlowOp):
            return None
        qubits = [circuit.find_bit(qubit).index for qubit in instruction.qubits]
        if measured.intersection(qubits):
            return None
        if operation.name == "measure":
            clbit = circuit.find_bit(instruction.clbits[0]).index
            if clbit in writes:
                return None
            writes[clbit] = qubits[0]
            measured.add(qubits[0])
            continue
        kept.append(instruction)
    record = bundle.layout.record_qubits
    if len(record) != bundle.layout.num_record_bits or any(
        writes.get(j) != qubit for j, qubit in enumerate(record)
    ):
        return None
    return kept


def _key_to_int(key) -> int:
    if isinstance(key, str):
        compact = key.replace(" ", "")
        if compact.startswith(("0x", "0X")):
            return int(compact, 16)
        if compact and set(compact) <= {"0", "1"}:
            return int(compact, 2)
        return int(compact, 0)
    return int(key)


def exact_probability_dict(
    bundle: CircuitBundle,
    basis: str = "ancilla",
    backend=None,
) -> dict[int, float]:
    """Return exact ideal probabilities of the record (and system) bits.

    Keys are integers with record bit ``j`` at bit position ``j`` (system bits
    follow); the default backend is :func:`default_simulator`. Bundles that
    measure their record in-circuit are accepted only when those measurements
    are terminal (static heavy-hex bundles); measure-reset trajectories and
    heavy-hex bundles with scratch measurements or reused ancillas are rejected.
    """

    basis = basis.lower()
    if basis not in {"ancilla", "z", "x"}:
        raise ValueError("basis must be 'ancilla', 'z', or 'x'.")
    if bundle.layout.dynamic_record_register_name is None:
        circuit = bundle.circuit.copy()
    else:
        circuit = _without_terminal_record_measurements(bundle)
        if circuit is None:
            raise ValueError(
                "Exact deferred probabilities do not support mid-circuit measurement "
                f"(architecture={bundle.protocol.architecture!r}, kind={bundle.kind!r}, "
                f"input_mode={bundle.protocol.input_mode!r}). Sample the bundle with "
                "sampled_counts, or use the closed forms in planted.py for one-step bundles."
            )
    qubits = list(bundle.layout.record_qubits)
    if basis in {"z", "x"}:
        if basis == "x":
            for qubit in bundle.layout.system_qubits:
                circuit.h(qubit)
        qubits.extend(bundle.layout.system_qubits)
    label = f"{basis}_probabilities"
    circuit.save_probabilities_dict(qubits=qubits, label=label)
    backend = backend or default_simulator(circuit.num_qubits)

    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=SparseEfficiencyWarning)
        compiled = transpile(circuit, backend, optimization_level=0)
        raw = backend.run(compiled).result().data(0)[label]
    probabilities = {
        _key_to_int(key): float(probability)
        for key, probability in raw.items()
        if float(probability) > 0
    }
    total = sum(probabilities.values())
    return {key: value / total for key, value in probabilities.items()}


def sampled_counts(
    bundle: CircuitBundle,
    basis: str = "ancilla",
    shots: int = 4096,
    seed: int | None = 2026,
    backend=None,
) -> dict[str, int]:
    """Run a finite-shot Aer experiment, including dynamic trajectories.

    The simulator seed is ``basis_seed(seed, basis)``, as in
    :class:`~gauge_simulation.executors.AerExecutor`. Aer
    seeds shot ``k`` of a dynamic circuit with ``seed_simulator + k``, so the
    raw ``seed`` would give the ``z`` and ``x`` runs of one seed, or two runs
    with neighbouring seeds, the same random numbers. ``None`` draws fresh
    entropy.
    """

    # Imported here: the executors package must not load with the Aer helpers.
    from ..executors.base import basis_seed, transpiler_seed

    if shots <= 0:
        raise ValueError("shots must be positive.")
    seed_simulator = basis_seed(seed, basis)
    options = {} if seed_simulator is None else {"seed_simulator": seed_simulator}
    backend = backend or default_simulator(bundle.circuit.num_qubits)
    measured = add_final_measurements(bundle, basis=basis)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=SparseEfficiencyWarning)
        compiled = transpile(
            measured, backend, optimization_level=0, seed_transpiler=transpiler_seed(seed)
        )
        counts = backend.run(compiled, shots=shots, **options).result().get_counts(0)
    return {str(key): int(value) for key, value in counts.items()}


def _record_bits_from_index(index: int, num_bits: int) -> tuple[int, ...]:
    return tuple((index >> bit) & 1 for bit in range(num_bits))


def exact_class_probabilities(
    bundle: CircuitBundle,
    backend=None,
) -> dict:
    probabilities = exact_probability_dict(bundle, basis="ancilla", backend=backend)
    rows = []
    for record_index, probability in probabilities.items():
        bits = _record_bits_from_index(record_index, bundle.layout.num_record_bits)
        record = record_from_bits(
            bundle.spec,
            bits,
            steps=bundle.protocol.steps,
            architecture=bundle.protocol.architecture,
        )
        rows.append(
            {
                "beta": bundle.protocol.beta,
                "ancilla_bitstring": record.ancilla_bitstring,
                "class_id": record.class_id,
                "cycle_fluxes": record.cycle_fluxes,
                "plaquette_fluxes": record.plaquette_fluxes,
                "flux_label": bundle.spec.lattice.format_fluxes(record.cycle_fluxes),
                "persistent_signs": record.persistent_signs,
                "probability": probability,
            }
        )
    branches = pd.DataFrame(rows).sort_values("probability", ascending=False).reset_index(drop=True)
    classes = (
        branches.groupby(
            ["beta", "class_id", "cycle_fluxes", "plaquette_fluxes", "flux_label"],
            as_index=False,
            sort=True,
        )
        .agg(
            probability=("probability", "sum"),
            num_branches=("ancilla_bitstring", "count"),
            persistent_probability=(
                "probability",
                lambda values: float(
                    values[
                        branches.loc[values.index, "persistent_signs"].to_numpy(dtype=bool)
                    ].sum()
                ),
            ),
        )
        .sort_values("class_id")
        .reset_index(drop=True)
    )
    if bundle.protocol.architecture == "coherent_reuse":
        # A final coherent record is not a time-resolved trajectory, so the
        # notion of sign persistence does not apply.
        classes["persistent_probability"] = np.nan
    return {"branches": branches, "classes": classes, "probabilities": probabilities}


def probability_sweep(
    spec: TFIMSpec,
    beta_values: Sequence[float],
    steps: int = 1,
    angle_mapping: str = "exact_kraus",
    architecture: str = "coherent_reuse",
    input_mode: str = "purification",
    backend=None,
    return_branches: bool = False,
) -> dict:
    class_tables = []
    branch_tables = []
    bundles = []
    backend = backend or default_simulator()
    for beta in beta_values:
        protocol = ITEProtocol(
            beta=beta,
            steps=steps,
            angle_mapping=angle_mapping,
            architecture=architecture,
            input_mode=input_mode,
        )
        bundle = build_tfim_circuit(spec, protocol)
        result = exact_class_probabilities(bundle, backend=backend)
        bundles.append(bundle)
        class_tables.append(result["classes"])
        if return_branches:
            branch_tables.append(result["branches"])
    output = {
        "classes": pd.concat(class_tables, ignore_index=True),
        "bundles": bundles,
    }
    if return_branches:
        output["branches"] = pd.concat(branch_tables, ignore_index=True)
    return output


def probability_diagnostics(
    exact_thermodynamics: pd.DataFrame,
    circuit_classes: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Distances between circuit and exact class weights at every beta of the circuit data.

    A class that is missing in ``circuit_classes`` (no shots) has probability 0 and counts
    in the distances. ``exact_thermodynamics`` must cover every beta and class of the
    circuit data. Returns the class table and one row of distances per beta.
    """

    reference = exact_thermodynamics.loc[
        exact_thermodynamics["beta"].isin(circuit_classes["beta"]),
        [
            "beta",
            "class_id",
            "flux_label",
            "annealed_class_weight",
            "multiplicity_weight",
        ],
    ]
    comparison = circuit_classes.merge(
        reference,
        on=["beta", "class_id", "flux_label"],
        how="outer",
    ).sort_values(["beta", "class_id"]).reset_index(drop=True)
    unknown = comparison.loc[comparison["annealed_class_weight"].isna(), ["beta", "class_id"]]
    if len(unknown):
        raise ValueError(
            "exact_thermodynamics has no row for these (beta, class_id): "
            f"{list(unknown.itertuples(index=False, name=None))}."
        )
    comparison["probability"] = comparison["probability"].fillna(0.0)
    comparison["annealed_probability_error"] = (
        comparison["probability"] - comparison["annealed_class_weight"]
    )
    comparison["uniform_probability_error"] = (
        comparison["probability"] - comparison["multiplicity_weight"]
    )
    rows = []
    for beta, group in comparison.groupby("beta", sort=True):
        rows.append(
            {
                "beta": float(beta),
                "total_variation_to_annealed": 0.5
                * float(np.abs(group["annealed_probability_error"]).sum()),
                "total_variation_to_uniform": 0.5
                * float(np.abs(group["uniform_probability_error"]).sum()),
                "max_abs_error_to_annealed": float(
                    np.abs(group["annealed_probability_error"]).max()
                ),
                "max_abs_error_to_uniform": float(
                    np.abs(group["uniform_probability_error"]).max()
                ),
            }
        )
    return comparison, pd.DataFrame(rows)


def sampled_class_probabilities(
    exact_classes: pd.DataFrame,
    shots: int = 4096,
    seed: int = 2026,
) -> pd.DataFrame:
    """Draw reproducible finite-shot class counts from ideal probabilities."""

    if shots <= 0:
        raise ValueError("shots must be positive.")
    rng = np.random.default_rng(seed)
    rows = []
    for beta, group in exact_classes.groupby("beta", sort=True):
        group = group.sort_values("class_id").reset_index(drop=True)
        probabilities = group["probability"].to_numpy(dtype=float).copy()
        probabilities = probabilities / probabilities.sum()
        counts = rng.multinomial(shots, probabilities)
        for row, count in zip(group.itertuples(), counts):
            probability = count / shots
            rows.append(
                {
                    "beta": float(beta),
                    "class_id": int(row.class_id),
                    "cycle_fluxes": row.cycle_fluxes,
                    "flux_label": row.flux_label,
                    "shots": int(count),
                    "probability": probability,
                    "probability_stderr": sqrt(
                        max(probability * (1 - probability), 0.0) / shots
                    ),
                }
            )
    return pd.DataFrame(rows)


def _joint_rows(
    bundle: CircuitBundle,
    probabilities: Mapping[int, float],
    basis: str,
) -> pd.DataFrame:
    n_record = bundle.layout.num_record_bits
    n_system = bundle.spec.num_system_qubits
    mask = (1 << n_record) - 1
    rows = []
    for joint_index, probability in probabilities.items():
        record_index = joint_index & mask
        system_index = joint_index >> n_record
        record_bits = _record_bits_from_index(record_index, n_record)
        system_bits = _record_bits_from_index(system_index, n_system)
        record = record_from_bits(
            bundle.spec,
            record_bits,
            steps=bundle.protocol.steps,
            architecture=bundle.protocol.architecture,
        )
        eigenvalues = tuple(1 if bit == 0 else -1 for bit in system_bits)
        if basis == "z":
            value = sum(
                coupling * sign * eigenvalues[u] * eigenvalues[v]
                for coupling, sign, (u, v) in zip(
                    bundle.spec.gamma,
                    record.bond_signs,
                    bundle.spec.lattice.edges,
                )
            )
        else:
            value = sum(
                coupling * sign * eigenvalues[vertex]
                for vertex, (coupling, sign) in enumerate(
                    zip(bundle.spec.eta, record.field_signs)
                )
            )
        rows.append(
            {
                "class_id": record.class_id,
                "cycle_fluxes": record.cycle_fluxes,
                "flux_label": bundle.spec.lattice.format_fluxes(record.cycle_fluxes),
                "record_index": record_index,
                "system_index": system_index,
                "probability": probability,
                "energy_sample": float(value),
            }
        )
    return pd.DataFrame(rows)


def exact_conditioned_energies(
    bundle: CircuitBundle,
    backend=None,
) -> dict:
    """Exact ideal class-conditioned energy using joint Z/X probabilities."""

    if bundle.protocol.steps != 1:
        raise ValueError(
            "Static branch-energy interpretation is enabled only for a one-step circuit."
        )
    backend = backend or default_simulator(bundle.circuit.num_qubits)
    z_probabilities = exact_probability_dict(bundle, "z", backend=backend)
    x_probabilities = exact_probability_dict(bundle, "x", backend=backend)
    z_rows = _joint_rows(bundle, z_probabilities, "z")
    x_rows = _joint_rows(bundle, x_probabilities, "x")

    def summarize(table: pd.DataFrame, value_name: str) -> pd.DataFrame:
        rows = []
        for keys, group in table.groupby(
            ["class_id", "cycle_fluxes", "flux_label"], sort=True
        ):
            probability = float(group["probability"].sum())
            rows.append(
                {
                    "class_id": keys[0],
                    "cycle_fluxes": keys[1],
                    "flux_label": keys[2],
                    f"{value_name}_probability": probability,
                    value_name: float(
                        np.sum(group["probability"] * group["energy_sample"])
                        / probability
                    ),
                }
            )
        return pd.DataFrame(rows)

    z_summary = summarize(z_rows, "zz_energy")
    x_summary = summarize(x_rows, "x_energy")
    classes = z_summary.merge(
        x_summary,
        on=["class_id", "cycle_fluxes", "flux_label"],
    )
    classes["probability"] = (
        classes["zz_energy_probability"] + classes["x_energy_probability"]
    ) / 2
    classes["energy_estimate"] = classes["zz_energy"] + classes["x_energy"]
    direct_energy = float(
        np.sum(z_rows["probability"] * z_rows["energy_sample"])
        + np.sum(x_rows["probability"] * x_rows["energy_sample"])
    )
    reconstructed = float(np.sum(classes["probability"] * classes["energy_estimate"]))
    return {
        "class_energies": classes,
        "z_joint": z_rows,
        "x_joint": x_rows,
        "direct_unconditioned_energy": direct_energy,
        "class_reconstructed_energy": reconstructed,
        "absolute_closure_error": abs(direct_energy - reconstructed),
    }


def _sample_joint_table(
    table: pd.DataFrame,
    shots: int,
    rng: np.random.Generator,
) -> pd.DataFrame:
    probabilities = table["probability"].to_numpy(dtype=float)
    counts = rng.multinomial(shots, probabilities / probabilities.sum())
    sampled = table.copy()
    sampled["count"] = counts
    return sampled.loc[sampled["count"] > 0].reset_index(drop=True)


def sampled_conditioned_energies(
    exact_conditioned: dict,
    shots: int = 4096,
    seed: int = 2026,
) -> dict:
    """Draw ideal finite-shot samples from exact joint probabilities."""

    if shots <= 0:
        raise ValueError("shots must be positive.")
    rng = np.random.default_rng(seed)
    z = _sample_joint_table(exact_conditioned["z_joint"], shots, rng)
    x = _sample_joint_table(exact_conditioned["x_joint"], shots, rng)

    def summarize(table: pd.DataFrame, value_name: str) -> pd.DataFrame:
        rows = []
        for keys, group in table.groupby(
            ["class_id", "cycle_fluxes", "flux_label"], sort=True
        ):
            values = group["energy_sample"].to_numpy(dtype=float)
            weights = group["count"].to_numpy(dtype=float)
            n = int(weights.sum())
            mean = float(np.average(values, weights=weights))
            variance = (
                float(np.sum(weights * (values - mean) ** 2) / (n - 1))
                if n > 1
                else np.nan
            )
            rows.append(
                {
                    "class_id": keys[0],
                    "cycle_fluxes": keys[1],
                    "flux_label": keys[2],
                    f"shots_{value_name}": n,
                    value_name: mean,
                    f"{value_name}_stderr": sqrt(max(variance, 0.0) / n)
                    if n > 1
                    else np.nan,
                }
            )
        return pd.DataFrame(rows)

    z_summary = summarize(z, "zz_energy")
    x_summary = summarize(x, "x_energy")
    classes = z_summary.merge(
        x_summary,
        on=["class_id", "cycle_fluxes", "flux_label"],
        how="outer",
    )
    for name in ("shots_zz_energy", "shots_x_energy"):
        classes[name] = classes[name].fillna(0).astype(int)
    classes["energy_estimate"] = classes["zz_energy"] + classes["x_energy"]
    classes["energy_stderr"] = np.sqrt(
        classes["zz_energy_stderr"] ** 2 + classes["x_energy_stderr"] ** 2
    )
    return {"class_energies": classes, "z_samples": z, "x_samples": x}
