"""Readout-mitigated one-step estimators and delta-method uncertainty propagation."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from math import sqrt
import warnings

import numpy as np
import pandas as pd
from qiskit import QuantumCircuit

from ..circuits import CircuitBundle, add_final_measurements
from .models import ReadoutCalibration, ReadoutErrors, _little_endian_bit_matrix


def measured_qubits(
    circuit: QuantumCircuit,
    physical_layout: Sequence[int] | None = None,
) -> tuple[int, ...]:
    """Qubit read into each classical bit: the last measurement that writes it.

    Earlier writes (e.g. the scratch measurements of the ``measure_plus``
    input, overwritten by the record) do not count. ``physical_layout`` maps
    circuit qubit ``i`` to device qubit ``physical_layout[i]``; leave it out
    for transpiled circuits, whose qubits already are device qubits.
    """

    writes: dict[int, int] = {}
    for instruction in circuit.data:
        if instruction.operation.name != "measure":
            continue
        clbit = circuit.find_bit(instruction.clbits[0]).index
        writes[clbit] = circuit.find_bit(instruction.qubits[0]).index
    missing = [clbit for clbit in range(circuit.num_clbits) if clbit not in writes]
    if missing:
        raise ValueError(f"Classical bits {missing} are never measured.")
    qubits = [writes[clbit] for clbit in range(circuit.num_clbits)]
    if physical_layout is not None:
        layout = tuple(int(q) for q in physical_layout)
        if max(qubits, default=-1) >= len(layout):
            raise ValueError("physical_layout is shorter than the circuit.")
        qubits = [layout[q] for q in qubits]
    return tuple(qubits)


def _weighted_mean_and_stderr(values: np.ndarray, weights: np.ndarray) -> tuple[float, float]:
    total = float(weights.sum())
    mean = float(np.sum(weights * values) / total)
    variance = float(np.sum(weights * (values - mean) ** 2) / max(total - 1.0, 1.0))
    return mean, sqrt(max(variance, 0.0) / total)


ReadoutSource = ReadoutErrors | ReadoutCalibration
_BASES = ("ancilla", "z", "x")


def _errors_of(source: ReadoutSource) -> ReadoutErrors:
    return source.errors if isinstance(source, ReadoutCalibration) else source


class ReadoutMitigator:
    r"""Readout-mitigated estimators for the runs of one bundle.

    ``readout`` is one source of errors for every run, or a mapping
    ``{basis: source}`` (e.g. the calibration measured inside each run's own
    job). A :class:`ReadoutErrors` source is taken as exact. The binomial
    uncertainty of a :class:`ReadoutCalibration` source is propagated to first
    order (delta method) into every standard error: ``stderr`` is then the
    total and ``calibration_stderr`` the calibration part (zero for exact
    sources and for raw estimates). One calibration object shared by several
    bases counts as one set of parameters; distinct objects as independent.

    ``circuits`` optionally maps a basis to the circuit that was executed
    (e.g. a transpiled circuit from a run directory, on device qubits). By
    default the bundle's measured circuit is used, mapped through
    ``bundle.physical_layout`` (heavy-hex bundles) or taken as is (logical
    qubit ``i`` = device qubit ``i``, e.g. Aer). The methods mirror the raw
    estimators of :mod:`.planted` and return the same columns, plus
    ``calibration_stderr``.
    """

    def __init__(
        self,
        bundle: CircuitBundle,
        readout: ReadoutSource | Mapping[str, ReadoutSource],
        circuits: Mapping[str, QuantumCircuit] | None = None,
    ) -> None:
        self.bundle = bundle
        self.readout = readout
        self._default: ReadoutSource | None
        self._by_basis: dict[str, ReadoutSource] = {}
        if isinstance(readout, (ReadoutErrors, ReadoutCalibration)):
            self._default = readout
        elif isinstance(readout, Mapping):
            self._default = None
            for basis, source in readout.items():
                name = str(basis).lower()
                if name not in _BASES:
                    raise ValueError(f"Unknown basis {basis!r} in readout; use {list(_BASES)}.")
                if not isinstance(source, (ReadoutErrors, ReadoutCalibration)):
                    raise TypeError(
                        f"readout[{basis!r}] must be a ReadoutErrors or a ReadoutCalibration."
                    )
                self._by_basis[name] = source
            if not self._by_basis:
                raise ValueError("readout must name the errors of at least one basis.")
        else:
            raise TypeError(
                "readout must be a ReadoutErrors, a ReadoutCalibration or a mapping "
                "{basis: ReadoutErrors | ReadoutCalibration}."
            )
        self._circuits = dict(circuits or {})
        self._qubits: dict[str, tuple[int, ...]] = {}
        sources = ([self._default] if self._default is not None else []) + list(
            self._by_basis.values()
        )
        # Calibration parameters: e0 of (calibration, qubit) at an even index, e1 right after.
        self._parameters: dict[tuple[int, int], int] = {}
        variances: list[float] = []
        for source in sources:
            if not isinstance(source, ReadoutCalibration):
                continue
            for qubit, pair in source.variances.items():
                if (id(source), qubit) not in self._parameters:
                    self._parameters[(id(source), qubit)] = len(variances)
                    variances.extend(pair)
        self._parameter_variances = np.array(variances, dtype=float)
        small = sorted(
            {
                q
                for source in sources
                for q in _errors_of(source).qubits
                if _errors_of(source).scale(q) < 0.5
            }
        )
        if small:
            warnings.warn(
                f"Readout scale factors below 0.5 on qubits {small}: mitigation "
                "inflates the variance strongly.",
                stacklevel=2,
            )

    # ---------------------------------------------------------------- sources
    def source(self, basis: str) -> ReadoutSource:
        """The errors (or calibration) used for the ``basis`` run."""

        name = str(basis).lower()
        source = self._by_basis.get(name, self._default)
        if source is None:
            raise KeyError(
                f"No readout errors for the {name!r} run; given for {sorted(self._by_basis)}."
            )
        return source

    def errors(self, basis: str) -> ReadoutErrors:
        """Point estimates of the errors used for the ``basis`` run."""

        return _errors_of(self.source(basis))

    def bit_qubits(self, basis: str) -> tuple[int, ...]:
        """Device qubit read into each classical bit of the ``basis`` circuit."""

        basis = basis.lower()
        if basis not in self._qubits:
            if basis in self._circuits:
                qubits = measured_qubits(self._circuits[basis])
            else:
                circuit = add_final_measurements(self.bundle, basis=basis)
                qubits = measured_qubits(circuit, getattr(self.bundle, "physical_layout", None))
            missing = sorted(set(qubits) - set(self.errors(basis).qubits))
            if missing:
                raise ValueError(
                    f"No readout errors for device qubits {missing} read in the {basis!r} circuit."
                )
            self._qubits[basis] = qubits
        return self._qubits[basis]

    def signs(
        self, counts: Mapping[str, float], basis: str, *, mitigate: bool = True
    ) -> tuple[np.ndarray, np.ndarray]:
        """Per-outcome signs (mitigated by default) and weights.

        Rows follow the positive entries of ``counts`` (weights may be
        probabilities); columns are classical bits ``0..C-1`` (record bits,
        then system bits for z/x).
        """

        qubits = self.bit_qubits(basis)
        weights = np.array([float(value) for value in counts.values()])
        if not np.all(np.isfinite(weights) & (weights >= 0)):
            raise ValueError("counts must be finite and non-negative.")
        keys = [key for key, weight in zip(counts, weights) if weight]
        if not keys:
            raise ValueError("counts must contain at least one positive entry.")
        bits = _little_endian_bit_matrix(keys, len(qubits))
        weights = weights[weights > 0]
        signs = (1 - 2 * bits).astype(float)
        if mitigate:
            errors = self.errors(basis)
            scale = np.array([errors.scale(q) for q in qubits])
            offset = np.array([errors.offset(q) for q in qubits])
            signs = (signs - offset[None, :]) / scale[None, :]
        return signs, weights

    # ------------------------------------------------- calibration uncertainty
    def _gradient(
        self, signs: np.ndarray, weights: np.ndarray, columns: Sequence[int], basis: str
    ) -> np.ndarray | None:
        r"""Gradient of the mean of :math:`\prod_{i\in T}\hat y_i` in the calibration parameters.

        With :math:`\partial\hat y/\partial e^0=(1+\hat y)/\lambda` and
        :math:`\partial\hat y/\partial e^1=-(1-\hat y)/\lambda`,

        .. math::

           \frac{\partial m_T}{\partial e^{0}_q}=\sum_{i\in T:\,q(i)=q}
           \frac{m_T+m_{T\setminus i}}{\lambda_q},\qquad
           \frac{\partial m_T}{\partial e^{1}_q}=\sum_{i\in T:\,q(i)=q}
           \frac{m_T-m_{T\setminus i}}{\lambda_q},

        where :math:`m_S` is the weighted mean of :math:`\prod_{i\in S}\hat y_i`
        (mitigated signs are never zero). ``None`` when the basis has no
        calibration source.
        """

        source = self.source(basis)
        if not isinstance(source, ReadoutCalibration) or len(columns) == 0:
            return None
        columns = [int(column) for column in columns]
        qubits = self.bit_qubits(basis)
        product = np.prod(signs[:, columns], axis=1)
        total = float(weights.sum())
        mean = float(np.sum(weights * product) / total)
        gradient = np.zeros(len(self._parameter_variances))
        for column in columns:
            rest = float(np.sum(weights * product / signs[:, column]) / total)
            qubit = qubits[column]
            index = self._parameters[(id(source), qubit)]
            scale = source.errors.scale(qubit)
            gradient[index] += (mean + rest) / scale
            gradient[index + 1] += (mean - rest) / scale
        return gradient

    def _calibration_stderr(self, gradient: np.ndarray | None) -> float:
        if gradient is None:
            return 0.0
        return sqrt(float(np.sum(gradient**2 * self._parameter_variances)))

    # -------------------------------------------------------------- estimators
    def term_correlators(
        self, z_counts: Mapping[str, float], x_counts: Mapping[str, float], *, mitigate: bool = True
    ) -> pd.DataFrame:
        """:math:`\\langle s_bz_uz_v\\rangle` (z run) and :math:`\\langle s_vx_v\\rangle` (x run)."""

        n_record = self.bundle.layout.num_record_bits
        z_signs, z_weights = self.signs(z_counts, "z", mitigate=mitigate)
        x_signs, x_weights = self.signs(x_counts, "x", mitigate=mitigate)
        rows = []
        for term in self.bundle.spec.terms:
            j = term.index
            if term.kind == "ZZ":
                u, v = term.sites
                columns = [j, n_record + u, n_record + v]
                signs, weights, basis = z_signs, z_weights, "z"
            else:
                (v,) = term.sites
                columns = [j, n_record + v]
                signs, weights, basis = x_signs, x_weights, "x"
            mean, stderr = _weighted_mean_and_stderr(np.prod(signs[:, columns], axis=1), weights)
            calibration = (
                self._calibration_stderr(self._gradient(signs, weights, columns, basis))
                if mitigate
                else 0.0
            )
            rows.append(
                {
                    "term": j,
                    "kind": term.kind,
                    "sites": term.sites,
                    "basis": basis,
                    "shots": float(weights.sum()),
                    "measured": mean,
                    "stderr": sqrt(stderr**2 + calibration**2),
                    "calibration_stderr": calibration,
                }
            )
        return pd.DataFrame(rows)

    def direct_energy_report(
        self, z_counts: Mapping[str, float], x_counts: Mapping[str, float], *, mitigate: bool = True
    ) -> dict[str, float]:
        """Direct energy :math:`E_Z+E_X` with its shot, calibration and total standard errors."""

        spec = self.bundle.spec
        n_record = self.bundle.layout.num_record_bits
        n_bonds = spec.num_bond_terms
        z_signs, z_weights = self.signs(z_counts, "z", mitigate=mitigate)
        x_signs, x_weights = self.signs(x_counts, "x", mitigate=mitigate)
        z_values = np.zeros(len(z_weights))
        x_values = np.zeros(len(x_weights))
        gradient = np.zeros(len(self._parameter_variances))
        compiled = spec.compiled_bond_signs
        for term in spec.terms:
            j = term.index
            if term.kind == "ZZ":
                u, v = term.sites
                coefficient = spec.gamma[j] * compiled[j]
                columns = [j, n_record + u, n_record + v]
                signs, weights, basis = z_signs, z_weights, "z"
                z_values += coefficient * np.prod(signs[:, columns], axis=1)
            else:
                (v,) = term.sites
                coefficient = spec.eta[j - n_bonds]
                columns = [j, n_record + v]
                signs, weights, basis = x_signs, x_weights, "x"
                x_values += coefficient * np.prod(signs[:, columns], axis=1)
            if mitigate:
                term_gradient = self._gradient(signs, weights, columns, basis)
                if term_gradient is not None:
                    gradient += coefficient * term_gradient
        z_mean, z_err = _weighted_mean_and_stderr(z_values, z_weights)
        x_mean, x_err = _weighted_mean_and_stderr(x_values, x_weights)
        shot = sqrt(z_err**2 + x_err**2)
        calibration = self._calibration_stderr(gradient)
        return {
            "energy": z_mean + x_mean,
            "stderr": sqrt(shot**2 + calibration**2),
            "shot_stderr": shot,
            "calibration_stderr": calibration,
        }

    def direct_energy(
        self, z_counts: Mapping[str, float], x_counts: Mapping[str, float], *, mitigate: bool = True
    ) -> tuple[float, float]:
        """Direct energy :math:`E_Z+E_X` and its (total) standard error."""

        report = self.direct_energy_report(z_counts, x_counts, mitigate=mitigate)
        return report["energy"], report["stderr"]

    def _flux_monomials(
        self, counts: Mapping[str, float], basis: str, mitigate: bool
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Per-outcome products over every subset of basis cycles.

        Returns the monomials (column ``s``: subset ``s`` of basis cycles, of
        the effective signs), the weights, the signs and, per subset, the
        bonds in the product (symmetric difference of the cycles).
        """

        spec = self.bundle.spec
        lattice = spec.lattice
        rank = lattice.cycle_rank
        if rank > 12:
            raise ValueError(f"cycle_rank={rank} is too large for the 2^rank flux moments.")
        signs, weights = self.signs(counts, basis, mitigate=mitigate)
        effective = signs[:, : spec.num_bond_terms] * np.asarray(spec.compiled_bond_signs)[None, :]
        incidence = np.zeros((rank, lattice.num_edges), dtype=bool)
        for k, cycle in enumerate(lattice.cycle_basis):
            incidence[k, list(cycle)] = True
        monomials = np.ones((len(weights), 2**rank))
        combined = np.zeros((2**rank, lattice.num_edges), dtype=bool)
        for subset in range(1, 2**rank):
            lowest = (subset & -subset).bit_length() - 1
            combined[subset] = combined[subset ^ (1 << lowest)] ^ incidence[lowest]
            monomials[:, subset] = np.prod(effective[:, combined[subset]], axis=1)
        return monomials, weights, signs, combined

    def _monomial_gradients(
        self, signs: np.ndarray, weights: np.ndarray, combined: np.ndarray, basis: str
    ) -> np.ndarray | None:
        """Gradient of every flux monomial (rows) in the calibration parameters (columns)."""

        if not isinstance(self.source(basis), ReadoutCalibration):
            return None
        compiled = np.asarray(self.bundle.spec.compiled_bond_signs)
        gradients = np.zeros((len(combined), len(self._parameter_variances)))
        for subset in range(1, len(combined)):
            bonds = np.flatnonzero(combined[subset])
            gradient = self._gradient(signs, weights, bonds, basis)
            if gradient is not None:
                gradients[subset] = np.prod(compiled[bonds]) * gradient
        return gradients

    def cycle_fluxes(
        self, counts: Mapping[str, float], basis: str = "ancilla", *, mitigate: bool = True
    ) -> pd.DataFrame:
        """Basis-cycle fluxes of the effective signs (columns as ``measurements.cycle_fluxes_from_counts``)."""

        lattice = self.bundle.spec.lattice
        monomials, weights, signs, combined = self._flux_monomials(counts, basis, mitigate)
        compiled = np.asarray(self.bundle.spec.compiled_bond_signs)
        rows = []
        for k, label in enumerate(lattice.cycle_labels):
            mean, stderr = _weighted_mean_and_stderr(monomials[:, 1 << k], weights)
            calibration = 0.0
            if mitigate:
                bonds = np.flatnonzero(combined[1 << k])
                gradient = self._gradient(signs, weights, bonds, basis)
                if gradient is not None:
                    calibration = self._calibration_stderr(np.prod(compiled[bonds]) * gradient)
            rows.append(
                {
                    "cycle": k,
                    "label": label,
                    "shots": float(weights.sum()),
                    "measured": mean,
                    "stderr": sqrt(stderr**2 + calibration**2),
                    "calibration_stderr": calibration,
                }
            )
        return pd.DataFrame(rows)

    def class_probabilities(
        self, counts: Mapping[str, float], basis: str = "ancilla", *, mitigate: bool = True
    ) -> pd.DataFrame:
        """Gauge-class probabilities from mitigated flux moments (Walsh-Hadamard transform).

        Columns: ``class_id`` (bit ``k`` set: flux ``k`` is −1), ``cycle_fluxes``,
        ``flux_label``, ``probability``, ``stderr``, ``calibration_stderr``.
        Mitigated probabilities are unbiased and may be slightly negative; they
        are not clipped.
        """

        lattice = self.bundle.spec.lattice
        rank = lattice.cycle_rank
        monomials, weights, signs, combined = self._flux_monomials(counts, basis, mitigate)
        characters = np.array(
            [
                [(-1) ** bin(subset & class_id).count("1") for subset in range(2**rank)]
                for class_id in range(2**rank)
            ],
            dtype=float,
        )
        per_shot = monomials @ characters.T / 2**rank
        calibration = np.zeros(2**rank)
        gradients = self._monomial_gradients(signs, weights, combined, basis) if mitigate else None
        if gradients is not None:
            class_gradients = characters @ gradients / 2**rank
            calibration = np.sqrt(class_gradients**2 @ self._parameter_variances)
        rows = []
        for class_id in range(2**rank):
            probability, stderr = _weighted_mean_and_stderr(per_shot[:, class_id], weights)
            fluxes = tuple(-1 if (class_id >> k) & 1 else 1 for k in range(rank))
            rows.append(
                {
                    "class_id": class_id,
                    "cycle_fluxes": fluxes,
                    "flux_label": lattice.format_fluxes(fluxes),
                    "probability": probability,
                    "stderr": sqrt(stderr**2 + float(calibration[class_id]) ** 2),
                    "calibration_stderr": float(calibration[class_id]),
                }
            )
        return pd.DataFrame(rows)

    def comparison(
        self,
        z_counts: Mapping[str, float],
        x_counts: Mapping[str, float],
        ancilla_counts: Mapping[str, float] | None = None,
    ) -> pd.DataFrame:
        """Raw and mitigated estimates next to the exact planted values.

        Rows as :func:`planted.planted_comparison` (per-term correlators,
        basis-cycle fluxes, direct energy). Columns: ``quantity``,
        ``expected``, ``raw``, ``raw_stderr``, ``mitigated``, ``stderr``
        (total), ``calibration_stderr``, ``z_score`` (mitigated − expected) /
        stderr.
        """

        from .. import planted

        planted._check_planted_bundle(self.bundle)
        spec = self.bundle.spec
        beta = self.bundle.protocol.beta
        mapping = self.bundle.protocol.angle_mapping
        predictions = planted.per_term_predictions(spec, beta, mapping)
        raw_terms = self.term_correlators(z_counts, x_counts, mitigate=False)
        terms = self.term_correlators(z_counts, x_counts)
        rows = []
        for prediction, raw, mitigated in zip(
            predictions.itertuples(index=False),
            raw_terms.itertuples(index=False),
            terms.itertuples(index=False),
        ):
            rows.append(
                (
                    f"term {prediction.term} {prediction.kind}{prediction.sites} "
                    f"<{prediction.correlator}>",
                    prediction.expected,
                    raw,
                    mitigated,
                )
            )
        flux_counts, flux_basis = (
            (ancilla_counts, "ancilla") if ancilla_counts is not None else (z_counts, "z")
        )
        raw_fluxes = self.cycle_fluxes(flux_counts, flux_basis, mitigate=False)
        fluxes = self.cycle_fluxes(flux_counts, flux_basis)
        for expected, raw, mitigated in zip(
            planted.cycle_flux_expectations(spec, beta, mapping),
            raw_fluxes.itertuples(index=False),
            fluxes.itertuples(index=False),
        ):
            rows.append((f"flux {mitigated.label}", float(expected), raw, mitigated))
        table = [
            {
                "quantity": label,
                "expected": float(expected),
                "raw": raw.measured,
                "raw_stderr": raw.stderr,
                "mitigated": mitigated.measured,
                "stderr": mitigated.stderr,
                "calibration_stderr": mitigated.calibration_stderr,
            }
            for label, expected, raw, mitigated in rows
        ]
        raw_energy = self.direct_energy_report(z_counts, x_counts, mitigate=False)
        energy = self.direct_energy_report(z_counts, x_counts)
        table.append(
            {
                "quantity": "direct energy",
                "expected": planted.native_energy(spec, beta, mapping),
                "raw": raw_energy["energy"],
                "raw_stderr": raw_energy["stderr"],
                "mitigated": energy["energy"],
                "stderr": energy["stderr"],
                "calibration_stderr": energy["calibration_stderr"],
            }
        )
        frame = pd.DataFrame(table)
        with np.errstate(divide="ignore", invalid="ignore"):
            frame["z_score"] = (frame["mitigated"] - frame["expected"]) / frame["stderr"]
        return frame
