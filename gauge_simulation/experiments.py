"""Small object-oriented facade over the unchanged physics and circuit code."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import TYPE_CHECKING, Any

from .circuits import CircuitBundle, build_tfim_circuit
from .config import ExecutionConfig, ExperimentConfig, OBSERVABLES
from .execution import CircuitExecution, decode_counts
from .executors import BackendExecutor, ExecutionJob, create_executor
from .measurements import conditioned_energy_from_counts
from .models import TFIMSpec
from .protocols import ITEProtocol

if TYPE_CHECKING:
    import pandas as pd


@dataclass(frozen=True)
class ExperimentResult:
    """Provider-neutral results plus their physical interpretation."""

    config: ExperimentConfig
    bundle: CircuitBundle
    executions: dict[str, CircuitExecution]
    analysis: dict[str, Any]
    warnings: tuple[str, ...] = field(default_factory=tuple)

    @property
    def interpretation(self) -> str:
        return self.bundle.interpretation

    @property
    def job_ids(self) -> dict[str, str | None]:
        return {basis: execution.job_id for basis, execution in self.executions.items()}

    @property
    def backend_names(self) -> dict[str, str]:
        return {
            basis: execution.backend_name
            for basis, execution in self.executions.items()
        }

    @property
    def classes(self):
        return self.analysis.get("class_energies", self.analysis.get("classes"))

    def save(
        self,
        output_root: str | Path = "runs",
        run_name: str | None = None,
        *,
        save_mpl: bool = True,
    ):
        """Save only when explicitly called."""

        from .workflows import save_experiment_result

        return save_experiment_result(
            self,
            output_root=output_root,
            run_name=run_name,
            save_mpl=save_mpl,
        )

    # Analysis in method form. Each method calls the module function named in its
    # docstring with this result's bundle and counts; the functions stay public.

    def counts(self, basis: str) -> dict[str, int]:
        """Counts of one measured basis: ``"ancilla"``, ``"z"`` or ``"x"``."""
        execution = self.executions.get(basis)
        if execution is None:
            raise KeyError(
                f"this result has no {basis!r} execution; it has {sorted(self.executions)}"
            )
        return execution.counts

    def decoded(self, basis: str = "ancilla") -> dict[str, object]:
        """Branch and class tables of one basis; see :func:`decode_counts`."""
        return decode_counts(self.bundle, self.counts(basis))

    def joint_counts(self, basis: str) -> pd.DataFrame:
        """Joint record and system counts of one basis; see :func:`joint_count_table`."""
        from .measurements import joint_count_table

        return joint_count_table(self.bundle, self.counts(basis), basis)

    def conditioned_energy(self) -> dict[str, object]:
        """Class-conditioned energies; see :func:`conditioned_energy_from_counts`."""
        return conditioned_energy_from_counts(self.bundle, self.counts("z"), self.counts("x"))

    def direct_energy(self) -> tuple[float, float]:
        """Energy estimate from the Z and X counts; see :func:`direct_energy_from_counts`."""
        from .measurements import direct_energy_from_counts

        return direct_energy_from_counts(self.bundle, self.counts("z"), self.counts("x"))

    def term_correlators(self) -> pd.DataFrame:
        """Per-term correlators; see :func:`term_correlators_from_counts`."""
        from .measurements import term_correlators_from_counts

        return term_correlators_from_counts(self.bundle, self.counts("z"), self.counts("x"))

    def cycle_fluxes(self, basis: str = "ancilla") -> pd.DataFrame:
        """Cycle fluxes measured in one basis; see :func:`cycle_fluxes_from_counts`."""
        from .measurements import cycle_fluxes_from_counts

        return cycle_fluxes_from_counts(self.bundle, self.counts(basis), basis)

    def planted_comparison(self) -> pd.DataFrame:
        """Measured values against the planted predictions; see :func:`planted_comparison`."""
        from .planted import planted_comparison

        ancilla = self.executions.get("ancilla")
        return planted_comparison(
            self.bundle, self.counts("z"), self.counts("x"), ancilla.counts if ancilla else None
        )

    def _repr_html_(self) -> str:
        from .display import experiment_result_html

        return experiment_result_html(self)


class GaugeITEExperiment:
    """Configure once, then run on Aer or a supported hardware executor.

    All bases of one experiment are measured on one device: with ``backend="auto"``
    its first job chooses the device, and the later ones keep to it.
    """

    def __init__(
        self,
        spec: TFIMSpec,
        protocol: ITEProtocol,
        *,
        executor: BackendExecutor | None = None,
        execution: ExecutionConfig | None = None,
        bundle: CircuitBundle | None = None,
    ) -> None:
        if executor is not None and execution is not None:
            raise ValueError("Pass either executor or execution, not both.")
        if bundle is not None and (bundle.spec != spec or bundle.protocol != protocol):
            raise ValueError("bundle must match spec and protocol.")
        self.spec = spec
        self.protocol = protocol
        self.execution_config = execution or ExecutionConfig()
        self.executor = executor or create_executor(self.execution_config)
        self._bundle: CircuitBundle | None = bundle
        self._device: str | None = None

    @classmethod
    def from_bundle(
        cls,
        bundle: CircuitBundle,
        *,
        executor: BackendExecutor | None = None,
        execution: ExecutionConfig | None = None,
    ) -> GaugeITEExperiment:
        """Wrap an existing :class:`CircuitBundle` (generic or heavy-hex)."""

        return cls(
            bundle.spec,
            bundle.protocol,
            executor=executor,
            execution=execution,
            bundle=bundle,
        )

    @property
    def bundle(self) -> CircuitBundle:
        if self._bundle is None:
            self._bundle = build_tfim_circuit(self.spec, self.protocol)
        return self._bundle

    def interpretation_notes(self, observable: str = "class_probabilities") -> tuple[str, ...]:
        notes = [f"Circuit interpretation: {self.protocol.interpretation}."]
        if self.protocol.architecture == "coherent_reuse" and self.protocol.steps > 1:
            notes.append(
                "The final coherent record is not a step-by-step disorder history; "
                "do not interpret it as one fixed Hamiltonian reused at every step."
            )
        if observable == "energy" and self.protocol.steps > 1:
            notes.append(
                "The reported multi-step energy is conditioned on the final "
                "operational record, not a static-Hamiltonian Gibbs class."
            )
        return tuple(notes)

    def _executor_on_device(self) -> BackendExecutor:
        """The executor; if it chooses devices itself, on that of this experiment's first job."""

        on_device = getattr(self.executor, "on_device", None)
        if self._device is None or on_device is None:
            return self.executor
        return on_device(self._device)

    def submit(self, basis: str = "ancilla") -> ExecutionJob:
        """Submit a raw basis measurement without waiting for its result."""

        job = self._executor_on_device().submit(self.bundle, basis=basis)
        self._device = job.backend_name
        return job

    def execute(self, basis: str = "ancilla") -> CircuitExecution:
        """Submit and wait for one raw basis measurement."""

        execution = self._executor_on_device().run(self.bundle, basis=basis)
        self._device = execution.backend_name
        return execution

    def run(self, observable: str = "class_probabilities") -> ExperimentResult:
        """Run a high-level observable and return a common result object."""

        observable = observable.lower()
        if observable not in OBSERVABLES:
            raise ValueError(f"observable must be one of {sorted(OBSERVABLES)}.")
        config = ExperimentConfig(
            spec=self.spec,
            protocol=self.protocol,
            observable=observable,
            execution=self.execution_config,
        )
        if observable in {"class_probabilities", "trajectory_records"}:
            execution = self.execute("ancilla")
            decoded = decode_counts(self.bundle, execution.counts)
            analysis = {
                **decoded,
                "interpretation": self.protocol.interpretation,
            }
            executions = {"ancilla": execution}
        else:
            z_execution = self.execute("z")
            try:
                x_execution = self.execute("x")
            except BaseException as exc:
                exc.add_note(
                    f"The Z job (id {z_execution.job_id}) on {z_execution.backend_name!r} finished "
                    "before this error; its counts are not saved."
                )
                raise
            analysis = conditioned_energy_from_counts(
                self.bundle,
                z_execution.counts,
                x_execution.counts,
            )
            executions = {"z": z_execution, "x": x_execution}
        return ExperimentResult(
            config=config,
            bundle=self.bundle,
            executions=executions,
            analysis=analysis,
            warnings=self.interpretation_notes(observable),
        )

    def with_protocol(self, **changes: Any) -> "GaugeITEExperiment":
        """Create a related experiment without mutating this one.

        The new experiment shares this one's executor and execution settings. A
        heavy-hex experiment is rebuilt with :func:`build_heavy_hex_bundle` on the
        same embedding and gate order. That circuit is always one ``exact_kraus``
        step with ``coherent_reuse``, so only ``beta``, ``input_mode`` and
        ``basis_bits`` can change: a change to ``steps``, ``angle_mapping`` or
        ``architecture`` raises ``ValueError``.
        """

        updated = replace(self.protocol, **changes)
        if self._bundle is not None and self._bundle.kind == "heavy_hex":
            fixed = [
                name
                for name in ("steps", "angle_mapping", "architecture")
                if getattr(updated, name) != getattr(self.protocol, name)
            ]
            if fixed:
                raise ValueError(
                    "A heavy-hex circuit is one exact_kraus step with coherent_reuse; "
                    "with_protocol can change only beta, input_mode and basis_bits, "
                    f"not {', '.join(fixed)}."
                )
            from .heavy_hex import build_heavy_hex_bundle, embedding_from_bundle

            rebuilt = build_heavy_hex_bundle(
                embedding_from_bundle(self._bundle),
                self.spec,
                updated.beta,
                input_strategy=updated.input_mode,
                basis_bits=updated.basis_bits,
                gate_order=(self._bundle.circuit.metadata or {}).get("gate_order", "pinned"),
            )
            derived = GaugeITEExperiment.from_bundle(rebuilt, executor=self.executor)
        else:
            derived = GaugeITEExperiment(self.spec, updated, executor=self.executor)
        # The executor already carries these settings; keep the record of them too.
        derived.execution_config = self.execution_config
        return derived


__all__ = ["ExperimentResult", "GaugeITEExperiment"]
