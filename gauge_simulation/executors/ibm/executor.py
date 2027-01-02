"""IBM Quantum Runtime executor with offline dry runs and submission lock."""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping, Sequence
import copy
import math
from typing import Any
import warnings

from qiskit import QuantumCircuit
from scipy.sparse import SparseEfficiencyWarning

from ...circuits import CircuitBundle, add_final_measurements
from ...execution import CircuitExecution
from ...heavy_hex import faulty_components
from ...mitigation import CALIBRATION_PREPARATIONS, measured_qubits
from ..base import (
    BackendExecutor,
    CompiledPlan,
    ExecutionJob,
    active_qubits,
    backend_name,
    basis_seed,
    check_basis,
    check_seed,
    is_dynamic_circuit,
    job_status_name,
    look_up_jobs,
    raw_job_id,
    transpiler_seed,
    two_qubit_gate_count,
    two_qubit_gate_counts,
)
from .backends import (
    EMULATOR_PREFIX,
    _json_number,
    check_faulty_components,
    check_native_layout,
    coupling_edges,
    fake_backend,
    is_local_backend,
    local_backend_selection,
    parse_emulator_name,
    plan_qpu_seconds,
    qpu_time_estimate,
    refresh_calibration,
    supports_dynamic_circuits,
    used_faulty_components,
)
from .calibration import (
    CALIBRATION_REGISTER,
    calibration_snapshot,
    execution_from_sampler_result,
    measured_device_qubits,
    readout_calibration_circuits,
    readout_calibration_payload,
    usage_seconds,
)

_LOCK_MESSAGE = (
    "IBM hardware submission is locked. Set submit=True in Python "
    "or add --submit on the command line after reviewing the job "
    "(run compile() or --dry-run first)."
)

#: Default wait (seconds) of :meth:`IBMRuntimeExecutor.server_dry_run` for its job.
SERVER_DRY_RUN_TIMEOUT = 600.0


class IBMRuntimeExecutor(BackendExecutor):
    """Compile and (only when unlocked) submit circuits through IBM Runtime SamplerV2.

    ``submit=False`` is the default safety lock.  The service loads a locally
    saved account profile; this class never accepts or stores an API token.

    ``initial_layout`` maps logical circuit qubit ``i`` to physical qubit
    ``initial_layout[i]``; by default the bundle's ``physical_layout`` is used
    (heavy-hex bundles).  ``require_swap_free=None`` resolves to ``True`` for
    heavy-hex bundles: then any SWAP, uncoupled two-qubit gate, qubit outside
    the layout or moved final layout makes :meth:`compile`/:meth:`submit`
    raise ``ValueError`` (a layout built for one device is rejected on
    another).  ``sampler_options`` are passed to ``SamplerV2(mode=backend,
    options=...)``; ``seed_transpiler`` makes layout/routing reproducible so a
    dry run and the later submission compile identically.  A fixed
    ``sampler_options["simulator"]["seed_simulator"]`` (local fake-backend
    runs) is turned into one seed per basis with
    :func:`~gauge_simulation.executors.base.basis_seed`, so
    the ancilla, z and x jobs do not share Aer's per-shot random numbers.

    ``readout_calibration=True`` adds two circuits to every job, after the
    measured circuit and with the same shots: every measured device qubit in
    |0>, then in |1> (:func:`readout_calibration_circuits`). Their counts are
    stored with the run's counts, and the run analysis mitigates readout
    errors with these same-job values (and their binomial uncertainty)
    instead of the published calibration, which drifts. It costs two more
    circuits' worth of shots per job (:attr:`CompiledPlan.metadata`
    ``["readout_calibration"]["qpu_time_estimate_seconds"]``).
    """

    provider = "ibm"
    reports_attempts = True

    def __init__(
        self,
        *,
        shots: int = 4096,
        backend: str | Any = "auto",
        profile: str | None = None,
        instance: str | None = None,
        optimization_level: int = 3,
        submit: bool = False,
        service: Any = None,
        initial_layout: Sequence[int] | None = None,
        sampler_options: Mapping[str, Any] | None = None,
        require_swap_free: bool | None = None,
        seed_transpiler: int | None = 2026,
        readout_calibration: bool = False,
    ) -> None:
        if isinstance(shots, bool) or int(shots) <= 0:
            raise ValueError("shots must be positive.")
        if optimization_level not in range(4):
            raise ValueError("optimization_level must be 0, 1, 2, or 3.")
        if require_swap_free not in (None, True, False):
            raise ValueError("require_swap_free must be True, False or None (auto).")
        if not isinstance(readout_calibration, bool):
            raise ValueError("readout_calibration must be true or false.")
        if sampler_options is not None and not isinstance(sampler_options, Mapping):
            raise ValueError(
                "sampler_options must be a mapping of SamplerV2 options, e.g. "
                "{'default_shots': 4096, 'twirling': {'enable_measure': True}}."
            )
        self.shots = int(shots)
        self.backend_selection = backend
        self.profile = profile
        self.instance = instance
        self.optimization_level = int(optimization_level)
        self.hardware_submission_enabled = bool(submit)
        self.initial_layout = _validated_layout(initial_layout)
        self.sampler_options = _checked_sampler_options(sampler_options)
        self.require_swap_free = require_swap_free
        self.seed_transpiler = check_seed(seed_transpiler, "seed_transpiler")
        self.readout_calibration = readout_calibration
        self._service = service
        self._fake_backends: dict[str, Any] = {}

    # ------------------------------------------------------------------ setup
    def _runtime_classes(self):
        try:
            from qiskit.transpiler import generate_preset_pass_manager
            from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
        except ImportError as exc:  # pragma: no cover - environment dependent
            raise ImportError("Install qiskit-ibm-runtime to use IBM Quantum backends.") from exc
        return QiskitRuntimeService, SamplerV2, generate_preset_pass_manager

    @property
    def service(self):
        """The Runtime service, created lazily from a saved profile.

        The saved account is looked up on disk first (no network), so a
        missing profile fails with instructions instead of a service error.
        """

        if self._service is None:
            service_class, _, _ = self._runtime_classes()
            _require_saved_account(service_class, self.profile)
            kwargs = {}
            if self.profile:
                kwargs["name"] = self.profile
            if self.instance:
                kwargs["instance"] = self.instance
            self._service = service_class(**kwargs)
        return self._service

    def swap_free_required(self, bundle: CircuitBundle) -> bool:
        if self.require_swap_free is not None:
            return bool(self.require_swap_free)
        return getattr(bundle, "kind", "generic") == "heavy_hex"

    def layout_for(self, bundle: CircuitBundle) -> tuple[int, ...] | None:
        if self.initial_layout is not None:
            return self.initial_layout
        return _validated_layout(getattr(bundle, "physical_layout", None))

    def resolve_backend(self):
        """Backend object of an explicit selection, without a circuit.

        Fake names (``"fake_fez"``) and backend objects resolve offline; a
        device name needs the saved profile (``QiskitRuntimeService(name=...)``),
        even for a dry run, because the target comes from IBM Quantum.
        ``"emulator:<device>"`` wraps the device in a local
        :class:`~gauge_simulation.backends.DeviceLikeEmulator`
        (``"emulator:fake_fez"`` offline; ``"emulator:ibm_fez"`` reads the
        device's current target and calibration with the saved profile and
        never submits to it). A ``":asap"`` suffix (``"emulator:fake_fez:asap"``)
        schedules idle time as soon as possible instead of as late as possible
        (``":alap"``, the default), and names the backend
        ``"emulator_<device>_asap"``. ``"auto"`` needs a circuit: use
        :meth:`select_backend`.
        """

        selection = self.backend_selection
        if not isinstance(selection, str):
            return selection
        key = selection.strip().lower()
        emulated = parse_emulator_name(selection)
        if emulated is not None:
            device_name, scheduling = emulated
            key = f"{EMULATOR_PREFIX}{device_name.lower()}:{scheduling}"
            if key not in self._fake_backends:
                from ...backends.emulator import DeviceLikeEmulator

                if device_name.lower().startswith("fake_"):
                    device = fake_backend(device_name)
                else:
                    kwargs = {"instance": self.instance} if self.instance else {}
                    device = self.service.backend(device_name, **kwargs)
                self._fake_backends[key] = DeviceLikeEmulator(device, scheduling=scheduling)
            return self._fake_backends[key]
        if key.startswith("fake_"):
            if key not in self._fake_backends:
                self._fake_backends[key] = fake_backend(key)
            return self._fake_backends[key]
        if key == "auto":
            raise ValueError(
                "backend='auto' picks a device per circuit; name the device (e.g. 'ibm_fez') "
                "or a fake backend (e.g. 'fake_fez')."
            )
        kwargs = {"instance": self.instance} if self.instance else {}
        return self.service.backend(selection.strip(), **kwargs)

    def _picks_device(self) -> bool:
        """``backend="auto"``: every selection asks for the device that is least busy then."""

        selection = self.backend_selection
        return isinstance(selection, str) and selection.strip().lower() == "auto"

    def on_device(self, name: str) -> IBMRuntimeExecutor:
        """This executor; with ``backend="auto"``, a copy that uses the device ``name``."""

        if not self._picks_device():
            return self
        fixed = copy.copy(self)
        fixed.backend_selection = str(name).strip()
        return fixed

    def select_backend(self, bundle: CircuitBundle):
        """Resolve the backend and check that it can run ``bundle`` now.

        Fake names and objects need no service.
        """

        dynamic = is_dynamic_circuit(bundle.circuit)
        if self._picks_device():
            backend = self.service.least_busy(
                min_num_qubits=bundle.circuit.num_qubits,
                operational=True,
                simulator=False,
                filters=supports_dynamic_circuits if dynamic else None,
            )
        else:
            backend = self.resolve_backend()
        self._check_device(backend, bundle)
        return backend

    @staticmethod
    def _check_device(backend: Any, bundle: CircuitBundle) -> None:
        """Raise ``ValueError`` if ``backend`` cannot run ``bundle`` now."""

        num_qubits = int(getattr(backend, "num_qubits", 0) or 0)
        if num_qubits < bundle.circuit.num_qubits:
            raise ValueError(
                f"Backend {backend_name(backend)!r} has {num_qubits} qubits; "
                f"the circuit requires {bundle.circuit.num_qubits}."
            )
        status_method = getattr(backend, "status", None)
        status = status_method() if callable(status_method) else None
        if status is not None and not getattr(status, "operational", True):
            raise ValueError(f"Backend {backend_name(backend)!r} is not operational.")
        if is_dynamic_circuit(bundle.circuit) and not supports_dynamic_circuits(backend):
            raise ValueError(
                f"Backend {backend_name(backend)!r} does not advertise the "
                "mid-circuit measure/reset support this dynamic circuit needs."
            )

    def _sampler_options_for(self, basis: str | None) -> dict[str, Any] | None:
        """Plain copy of ``sampler_options``; with ``basis``, a per-basis simulator seed."""

        if not self.sampler_options:
            return None
        options = _plain_mapping(self.sampler_options)
        simulator = options.get("simulator")
        if basis is not None and isinstance(simulator, dict) and "seed_simulator" in simulator:
            simulator["seed_simulator"] = basis_seed(simulator["seed_simulator"], basis)
        return options

    def _make_sampler(self, backend: Any, basis: str | None = None):
        _, sampler_class, _ = self._runtime_classes()
        options = self._sampler_options_for(basis)
        try:
            if options:
                return sampler_class(mode=backend, options=options)
            return sampler_class(mode=backend)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Invalid sampler_options {self.sampler_options!r}: {exc}") from exc

    def _plan_backend_name(self, plan: Any) -> str:
        plan_backend = getattr(plan, "backend", None)
        if plan_backend is not None:
            return backend_name(plan_backend).strip()
        return str(getattr(plan, "backend_name", "") or "").strip()

    def _check_plan_backend(self, plan: CompiledPlan) -> None:
        """Reject a plan whose backend disagrees with this executor's explicit selection."""

        selection = self.backend_selection
        plan_backend = getattr(plan, "backend", None)
        actual = self._plan_backend_name(plan)
        if isinstance(selection, str):
            key = selection.strip().lower()
            if key == "auto":
                return
            emulated = parse_emulator_name(selection)
            if emulated is not None:
                device, scheduling = emulated
                suffix = "" if scheduling == "alap" else f"_{scheduling}"
                expected = f"emulator_{device}{suffix}".lower()
            else:
                expected = key
            if actual and actual.lower() != expected:
                raise ValueError(
                    f"Plan was compiled for backend {actual!r}, but this executor is "
                    f"configured for {selection!r}."
                )
            if (
                (key.startswith("fake_") or emulated is not None)
                and plan_backend is not None
                and not is_local_backend(plan_backend)
            ):
                raise ValueError(
                    f"Plan carries remote backend {actual!r}, but this executor is "
                    f"configured for local backend {selection!r}."
                )
            return
        expected_name = backend_name(selection).strip()
        if plan_backend is not None and plan_backend is not selection:
            expected_has_name = getattr(selection, "name", None) is not None
            actual_has_name = getattr(plan_backend, "name", None) is not None
            if (
                not expected_has_name
                or not actual_has_name
                or actual.lower() != expected_name.lower()
                or is_local_backend(plan_backend) != is_local_backend(selection)
            ):
                raise ValueError(
                    f"Plan was compiled for backend {actual!r}, but this executor is "
                    f"configured for {expected_name!r}."
                )
        elif plan_backend is None and actual and actual.lower() != expected_name.lower():
            raise ValueError(
                f"Plan was compiled for backend {actual!r}, but this executor is "
                f"configured for {expected_name!r}."
            )

    @staticmethod
    def _new_problems(
        plan: CompiledPlan, backend: Any, dry_run: Mapping[str, Any] | None = None
    ) -> list[str]:
        """Broken couplers and qubits that ``plan`` uses, without those known since a dry run.

        ``dry_run`` is the metadata of the plan from that dry run; by default, of ``plan``.
        """

        known = (plan.metadata if dry_run is None else dry_run).get("faulty_components")
        return check_faulty_components(plan.transpiled_circuit, backend, known)

    def _backend_for_plan(self, bundle: CircuitBundle, plan: CompiledPlan, refusal: str) -> Any:
        """The backend that runs ``plan``; ``ValueError`` if it may not run there now."""

        fixed = self.swap_free_required(bundle)
        if fixed and plan.problems:
            raise ValueError(f"{refusal} a plan with layout problems: " + "; ".join(plan.problems))
        self._check_plan_backend(plan)
        backend = plan.backend if plan.backend is not None else self.select_backend(bundle)
        refresh_calibration(backend)
        self._check_device(backend, bundle)
        if problems := self._new_problems(plan, backend):
            raise ValueError(
                f"{refusal} a plan with layout problems on the current calibration of "
                f"{backend_name(backend)!r}: " + "; ".join(problems)
                + (". Re-embed the patch." if fixed else ". Compile the circuit again.")
            )
        return backend

    def _single_plan_backend_names(self, plans: Mapping[str, Any], message: str) -> list[str]:
        names = sorted({self._plan_backend_name(plan) for plan in plans.values()} - {""})
        if len(names) > 1:
            raise ValueError(f"{message}: {names}.")
        return names

    # ---------------------------------------------------------------- compile
    def compile(
        self, bundle: CircuitBundle, basis: str = "ancilla", *, backend: Any = None
    ) -> CompiledPlan:
        """Dry run: build, transpile and check the measured circuit; never submits."""

        basis = check_basis(basis)
        _, _, pass_manager_factory = self._runtime_classes()
        backend = self.select_backend(bundle) if backend is None else backend
        name = backend_name(backend)
        measured = add_final_measurements(bundle, basis=basis)
        dynamic = is_dynamic_circuit(measured)
        layout = self.layout_for(bundle)
        if layout is not None:
            if len(layout) != measured.num_qubits:
                raise ValueError(
                    f"initial_layout has {len(layout)} entries but the circuit has "
                    f"{measured.num_qubits} qubits (logical qubit i -> physical layout[i])."
                )
            num_qubits = int(getattr(backend, "num_qubits", 0) or 0)
            if max(layout) >= num_qubits:
                raise ValueError(
                    f"initial_layout uses physical qubit {max(layout)} but backend "
                    f"{name!r} has {num_qubits} qubits."
                )
        pass_manager = pass_manager_factory(
            backend=backend,
            optimization_level=self.optimization_level,
            initial_layout=list(layout) if layout is not None else None,
            seed_transpiler=transpiler_seed(self.seed_transpiler),
        )
        swap_peak = {"count": 0}

        def track_swaps(pass_=None, dag=None, **_kwargs) -> None:
            if dag is not None:
                swap_peak["count"] = max(swap_peak["count"], dag.count_ops().get("swap", 0))

        with warnings.catch_warnings():
            # PauliEvolution synthesis uses scipy.sparse.expm; its format hints are noise.
            warnings.filterwarnings("ignore", category=SparseEfficiencyWarning)
            try:
                compiled = pass_manager.run(measured, callback=track_swaps)
            except Exception as exc:
                faulty = faulty_components(backend, max_readout_error=math.inf)[0]
                if faulty.isdisjoint(layout or ()):
                    raise
                raise ValueError(  # Qiskit finds no gates on them and does not say so
                    f"Compilation for {name!r} failed: qubits {sorted(faulty & set(layout))} of "
                    "the requested layout are faulty. Re-embed the patch for this backend (on "
                    "its current calibration)."
                ) from exc
        transpile_layout = getattr(compiled, "layout", None)
        initial = final = None
        if transpile_layout is not None:
            initial = tuple(
                int(q) for q in transpile_layout.initial_index_layout(filter_ancillas=True)
            )
            final = tuple(int(q) for q in transpile_layout.final_index_layout(filter_ancillas=True))
        problems = tuple(
            check_native_layout(
                compiled,
                layout,
                coupling_edges(backend),
                swap_count=swap_peak["count"],
            )
            + check_faulty_components(compiled, backend)
        )
        if self.swap_free_required(bundle) and problems:
            raise ValueError(
                f"Compilation for {name!r} is not SWAP-free on working couplers of the "
                "requested layout: "
                + "; ".join(problems)
                + ". Re-embed the patch for this backend (on its current calibration) "
                "or pass require_swap_free=False."
            )
        self._make_sampler(backend)  # validates sampler_options during the dry run
        calibration_circuits: tuple[QuantumCircuit, ...] = ()
        extra: dict[str, Any] = {}
        if faulty := used_faulty_components(compiled, backend):
            extra["faulty_components"] = faulty
        if self.readout_calibration:
            calibration_circuits, extra["readout_calibration"] = self._compile_readout_calibration(
                compiled, backend, pass_manager_factory
            )
        return CompiledPlan(
            provider=self.provider,
            backend_name=name,
            basis=basis,
            measured_circuit=measured,
            transpiled_circuit=compiled,
            optimization_level=self.optimization_level,
            num_qubits=int(measured.num_qubits),
            physical_qubits=active_qubits(compiled),
            depth=int(compiled.depth() or 0),
            two_qubit_gate_counts=two_qubit_gate_counts(compiled),
            two_qubit_gate_count=two_qubit_gate_count(compiled),
            swap_count=int(swap_peak["count"]),
            initial_layout=initial,
            final_layout=final,
            dynamic=dynamic,
            problems=problems,
            metadata={
                "requested_layout": None if layout is None else list(layout),
                "require_swap_free": self.swap_free_required(bundle),
                "seed_transpiler": self.seed_transpiler,
                "bundle_kind": getattr(bundle, "kind", "generic"),
                "layout_backend": getattr(bundle, "layout_backend", None),
                "local_backend": is_local_backend(backend),
                "qpu_time_estimate": qpu_time_estimate(compiled, backend, self.shots),
                **extra,
            },
            calibration_circuits=calibration_circuits,
            backend=backend,
        )

    def _compile_readout_calibration(
        self, compiled: QuantumCircuit, backend: Any, pass_manager_factory: Any
    ) -> tuple[tuple[QuantumCircuit, ...], dict[str, Any]]:
        """Transpile the calibration circuits onto the device qubits ``compiled`` measures."""

        qubits = measured_device_qubits(compiled)
        if not qubits:
            raise ValueError("The circuit measures no qubit, so there is no readout to calibrate.")
        pass_manager = pass_manager_factory(
            backend=backend,
            optimization_level=self.optimization_level,
            initial_layout=list(qubits),
            seed_transpiler=transpiler_seed(self.seed_transpiler),
        )
        circuits = tuple(
            pass_manager.run(circuit) for circuit in readout_calibration_circuits(len(qubits))
        )
        for prepared, circuit in zip(CALIBRATION_PREPARATIONS, circuits):
            if measured_qubits(circuit) != qubits:
                raise RuntimeError(
                    f"The all-|{prepared}> calibration circuit reads device qubits "
                    f"{list(measured_qubits(circuit))}, not {list(qubits)}."
                )
        estimates = [qpu_time_estimate(circuit, backend, self.shots) for circuit in circuits]
        seconds = (
            None
            if any(estimate is None for estimate in estimates)
            else round(sum(float(estimate["seconds"]) for estimate in estimates), 3)
        )
        return circuits, {
            "qubits": list(qubits),
            "preparations": list(CALIBRATION_PREPARATIONS),
            "pubs": list(range(1, len(circuits) + 1)),
            "register": CALIBRATION_REGISTER,
            "shots_per_circuit": self.shots,
            "qpu_time_estimate_seconds": seconds,
        }

    # ----------------------------------------------------------------- submit
    def submit(self, bundle: CircuitBundle, basis: str = "ancilla") -> ExecutionJob:
        if not self.hardware_submission_enabled:
            raise PermissionError(_LOCK_MESSAGE)
        refresh_calibration(self.backend_selection)  # a device object keeps its first one
        return self.submit_plan(bundle, self.compile(bundle, basis=basis))

    def _check_submission(self, bundle: CircuitBundle, plan: CompiledPlan | None) -> Any:
        """The backend that runs ``plan`` (``None`` without a plan); sends nothing.

        Raises if submission is locked or if ``plan`` may not be sent there now.
        """

        if not self.hardware_submission_enabled:
            raise PermissionError(_LOCK_MESSAGE)
        if plan is None:
            return None
        return self._backend_for_plan(bundle, plan, "Refusing to submit")

    def check_for_run(
        self, bundle: CircuitBundle, basis: str, plan: Any = None, *, record: Any = None
    ) -> None:
        self._check_submission(bundle, plan)

    def submit_plan(
        self,
        bundle: CircuitBundle,
        plan: CompiledPlan,
        *,
        on_job: Callable[[ExecutionJob], None] | None = None,
    ) -> ExecutionJob:
        """Submit exactly the transpiled circuit of a previous :meth:`compile`.

        A plan is refused if its device is not operational now, if a qubit or a coupler
        that it uses broke since it was compiled, or (``RuntimeError``) if IBM gives no
        current calibration. After these checks, right before the circuit is sent to a
        device, ``on_job`` gets the job, which has no id yet.
        """

        backend = self._check_submission(bundle, plan)
        sampler = self._make_sampler(backend, basis=plan.basis)
        seed_simulator = ((self._sampler_options_for(plan.basis) or {}).get("simulator") or {}).get(
            "seed_simulator"
        )
        calibration = (
            plan.metadata.get("readout_calibration") if plan.calibration_circuits else None
        )
        name = backend_name(backend)
        job_metadata: dict[str, Any] = {
            "basis": plan.basis,
            "shots": self.shots,
            "run_settings": {"backend": name, **self.run_settings()},
        }
        if calibration is not None:
            job_metadata["readout_calibration"] = {
                key: calibration[key] for key in ("qubits", "preparations", "pubs", "register")
            }
        if on_job is not None and not is_local_backend(backend):
            on_job(
                ExecutionJob(
                    provider=self.provider,
                    backend=name,
                    loader=lambda _raw: _raw,
                    job_ids=(),
                    metadata=job_metadata,
                )
            )
        raw_job = sampler.run(
            [plan.transpiled_circuit, *plan.calibration_circuits], shots=self.shots
        )
        identifier = raw_job_id(raw_job)

        def load(job) -> CircuitExecution:
            results = job.result()
            metadata: dict[str, Any] = {
                "usage_seconds": usage_seconds(job),
                "seed_simulator": seed_simulator,
            }
            if calibration is not None:
                metadata["readout_calibration"] = readout_calibration_payload(results, calibration)
            return execution_from_sampler_result(
                results[0],
                bundle=bundle,
                basis=plan.basis,
                measured=plan.measured_circuit,
                compiled=plan.transpiled_circuit,
                backend_name=name,
                job_id=identifier,
                metadata=metadata,
                provider=self.provider,
            )

        return ExecutionJob(
            provider=self.provider,
            backend=name,
            raw_job=raw_job,
            loader=load,
            job_id=identifier,
            metadata=job_metadata,
        )

    # --------------------------------------------------------- server dry run
    def server_dry_run(
        self,
        bundle: CircuitBundle,
        plan: CompiledPlan,
        *,
        timeout: float | None = SERVER_DRY_RUN_TIMEOUT,
    ) -> dict[str, Any]:
        """Check a compiled plan on IBM's servers without QPU time (Runtime ``dry_run``).

        Sends exactly the pubs of :meth:`submit_plan` (the experiment circuit,
        then any readout-calibration circuits) with ``SamplerV2.run(...,
        dry_run=True)`` (qiskit-ibm-runtime 0.52 or later). IBM runs them on
        the device's ``mock_`` counterpart: the job is validated server-side
        and its QPU time is estimated, and the results are random mock data.
        They are decoded once, to check that this package reads the server's
        result format, and never stored. The job lives on IBM Quantum (no QPU
        time), so a device backend and the saved profile are needed; local and
        fake backends are refused, because Runtime ignores the flag there.
        IBM notes that access to the dry run may be restricted, so its errors are
        reported, not raised; a plan that :meth:`submit_plan` would refuse is refused
        here too. ``timeout`` bounds the wait for the job in seconds (``None``: no
        limit; ``0``: return after submitting).

        Returns ``basis``, ``backend``, ``pubs``, ``shots``, ``job_id``,
        ``status``, ``quantum_seconds_estimate`` (IBM's),
        ``local_estimate_seconds`` (this package's rough estimate of the same
        pubs), ``decoded``, ``note`` and, when something failed, ``error``.
        """

        if timeout is not None and not float(timeout) >= 0:
            raise ValueError("timeout must be None or a non-negative number of seconds.")
        backend = self._backend_for_plan(bundle, plan, "Refusing a dry run of")
        name = backend_name(backend)
        if is_local_backend(backend):
            raise ValueError(
                f"Server dry runs need an IBM device backend; {name!r} runs locally, where "
                "Runtime ignores dry_run. Name the device (e.g. 'ibm_fez') with a saved profile."
            )
        calibration = (
            plan.metadata.get("readout_calibration") if plan.calibration_circuits else None
        )
        pubs = [plan.transpiled_circuit, *plan.calibration_circuits]
        local = plan_qpu_seconds(plan.metadata)
        report: dict[str, Any] = {
            "basis": plan.basis,
            "backend": name,
            "pubs": len(pubs),
            "shots": self.shots,
            "job_id": None,
            "status": None,
            "quantum_seconds_estimate": None,
            "local_estimate_seconds": None if local is None else round(local, 3),
            "decoded": False,
            "note": "dry run on the device's mock counterpart: no QPU time, random mock data",
        }
        sampler = self._make_sampler(backend, basis=plan.basis)
        try:
            job = sampler.run(pubs, shots=self.shots, dry_run=True)
        except Exception as exc:  # noqa: BLE001 - access limits and validation errors are results
            report["error"] = f"{type(exc).__name__}: {exc}"
            if isinstance(exc, TypeError) and "dry_run" in str(exc):
                report["error"] += " (SamplerV2 dry runs need qiskit-ibm-runtime 0.52 or later)"
            return report
        report["job_id"] = raw_job_id(job)
        if timeout is None or timeout > 0:
            try:
                results = job.result(timeout=timeout)
                execution = execution_from_sampler_result(
                    results[0],
                    bundle=bundle,
                    basis=plan.basis,
                    measured=plan.measured_circuit,
                    compiled=plan.transpiled_circuit,
                    backend_name=name,
                    job_id=report["job_id"],
                )
                if calibration is not None:
                    readout_calibration_payload(results, calibration)
                report["decoded"] = execution.shots == self.shots
                if not report["decoded"]:
                    report["error"] = (
                        f"The result decoded to {execution.shots} shots; {self.shots} were sent."
                    )
            except Exception as exc:  # noqa: BLE001 - reported with the job id for a later look
                report["error"] = f"{type(exc).__name__}: {exc}"
        try:
            report["status"] = job_status_name(job)
        except Exception:  # noqa: BLE001 - status needs the network
            report["status"] = None
        try:
            estimate = job.usage_estimation
        except Exception:  # noqa: BLE001 - the estimate may not exist yet
            estimate = None
        if isinstance(estimate, Mapping):
            report["quantum_seconds_estimate"] = _json_number(estimate.get("quantum_seconds"))
        return report

    # -------------------------------------------------------------- retrieval
    def retrieve_job(self, job_id: str):
        """Fetch a previously submitted Runtime job by id (``service.job``)."""

        return self.service.job(str(job_id))

    def job_status(self, job_id: str) -> str:
        return job_status_name(self.retrieve_job(job_id))

    # --------------------------------------------------- run-lifecycle hooks
    def run_options(self) -> dict[str, Any]:
        return {
            "initial_layout": self.initial_layout,
            "require_swap_free": self.require_swap_free,
            "seed_transpiler": self.seed_transpiler,
            "readout_calibration": self.readout_calibration,
        }

    def with_run_settings(self, settings: Mapping[str, Any]) -> IBMRuntimeExecutor:
        """Copy of this executor (same device selection, account and lock) with saved settings.

        ``settings`` uses the names of :meth:`run_settings` plus the ``backend`` they were
        saved for; an executor configured for another device is refused, and one with
        ``backend="auto"`` keeps to that device.
        """

        saved = {**self.run_settings(), **settings}
        source = self
        if "backend" in saved:
            self._check_run_backend(saved["backend"], local_backend=False)
            source = self.on_device(saved["backend"])
        options = IBMRuntimeExecutor.run_options(self)  # a subclass can record more of them
        names = ("shots", "optimization_level", "sampler_options", *options)
        checked = IBMRuntimeExecutor(**{name: saved[name] for name in names})
        restored = copy.copy(source)
        for name in names:
            setattr(restored, name, getattr(checked, name))
        return restored

    def is_local_run(self, plans: Mapping[str, Any] | None = None) -> bool:
        return any(
            bool(getattr(plan, "metadata", {}).get("local_backend"))
            for plan in (plans or {}).values()
        )

    def compile_for_run(
        self,
        bundle: CircuitBundle,
        bases: Sequence[str],
        plans: Mapping[str, Any] | None = None,
    ) -> dict[str, Any]:
        """Compile missing bases on one backend so every basis shares one calibration."""

        compiled: dict[str, Any] = dict(plans or {})
        for plan in compiled.values():
            self._check_plan_backend(plan)
        names = self._single_plan_backend_names(
            compiled, "All plans in a run must target one IBM backend; got"
        )
        pinned = next(
            (plan.backend for plan in compiled.values() if getattr(plan, "backend", None) is not None),
            None,
        )
        missing = [basis for basis in bases if basis not in compiled]
        if missing and pinned is None:
            pinned = (self.on_device(names[0]) if names else self).select_backend(bundle)
        for basis in missing:
            compiled[basis] = self.compile(bundle, basis, backend=pinned)
        return compiled

    def _check_run_backend(self, run_backend: str, local_backend: bool) -> None:
        """Reject an executor whose backend selection disagrees with a saved run's backend.

        ``'auto'`` never resumes a run on a local backend (fake or emulator), which
        could otherwise reach IBM devices; any other selection must name the run's
        backend.
        """

        run_name = str(run_backend).strip()
        selection = self.backend_selection
        if isinstance(selection, str):
            key = selection.strip().lower()
            if key == "auto":
                local_selection = local_backend_selection(run_name)
                if local_backend or local_selection is not None:
                    backend = "<the same backend object>"
                    if local_selection is not None:
                        backend = repr(local_selection)
                    raise ValueError(
                        f"Run was created on local backend {run_name!r}, but this executor "
                        "picks IBM devices (backend='auto'). Submit it with "
                        f"IBMRuntimeExecutor(backend={backend})."
                    )
                return
            emulated = parse_emulator_name(selection)
            if emulated is not None:
                device, scheduling = emulated
                suffix = "" if scheduling == "alap" else f"_{scheduling}"
                expected = f"emulator_{device}{suffix}"
            else:
                expected = key
            label = selection
        else:
            expected = backend_name(selection).strip()
            label = expected
        if expected.lower() != run_name.lower():
            raise ValueError(
                f"Run was created on backend {run_name!r}, but this executor is configured "
                f"for {label!r}."
            )

    def compile_for_saved_run(
        self,
        bundle: CircuitBundle,
        bases: Sequence[str],
        plans: Mapping[str, Any] | None = None,
        *,
        run_backend: str,
        local_backend: bool,
        compile_stats: Mapping[str, Mapping[str, Any]] | None = None,
    ) -> dict[str, Any]:
        """Plans to submit ``bases`` of a saved run on the run's own backend.

        A run loaded from disk has no compiled plans, and recompiling with
        ``backend='auto'`` would pick a device per basis. The missing bases are
        compiled for the manifest's backend instead, and an executor whose
        selection disagrees with the run (another device, or local versus
        remote) is rejected before any sampler is created. Plans of another
        local backend object with the same name are compiled again for this
        executor's own: an emulator with other errors can have that name.
        Given ``plans`` are checked against the current calibration, and
        compiled again if a qubit or a coupler that they use broke since. A
        circuit for a device that still uses it, e.g. because of a fixed
        ``initial_layout``, is refused. What the circuit of the dry run used
        although it was broken stops nothing; the run saved it in
        ``compile_stats``.
        """

        self._check_run_backend(run_backend, local_backend)
        compiled: dict[str, Any] = dict(plans or {})
        own = self.backend_selection
        if not isinstance(own, str) and is_local_backend(own):
            compiled = {
                basis: plan
                for basis, plan in compiled.items()
                if getattr(plan, "backend", None) in (None, own)
            }
        for plan in compiled.values():
            self._check_plan_backend(plan)
        names = self._single_plan_backend_names(
            compiled, "All plans in a run must target one IBM backend; got"
        )
        if names and names[0].lower() != str(run_backend).strip().lower():
            raise ValueError(
                f"Plans target backend {names[0]!r}, but the run was created on {run_backend!r}."
            )
        backends = [getattr(plan, "backend", None) for plan in compiled.values()]
        pinned = next((backend for backend in backends if backend is not None), None)
        if pinned is None and any(basis not in compiled for basis in bases):
            pinned = self.on_device(run_backend).resolve_backend()
        if pinned is not None:
            refresh_calibration(pinned)
            self._check_device(pinned, bundle)
            # Compiled again, a circuit avoids what broke since, or it is refused.
            compiled = {
                basis: plan
                for basis, plan in compiled.items()
                if not self._new_problems(plan, pinned)
            }
        for basis in bases:
            if basis in compiled:
                continue
            plan = compiled[basis] = self.compile(bundle, basis, backend=pinned)
            dry_run = (compile_stats or {}).get(basis, {}).get("metadata") or {}
            if not local_backend and (problems := self._new_problems(plan, pinned, dry_run)):
                raise ValueError(
                    f"Refusing to submit basis {basis!r}: compiled again, its circuit still uses "
                    f"parts of {backend_name(pinned)!r} that are broken now and that the run did "
                    "not save as known when it was created: "
                    + "; ".join(problems)
                    + ". Create a new run with another initial_layout or device."
                )
        return compiled

    def run_calibration(self, plans: Mapping[str, Any]) -> dict[str, Any] | None:
        self._single_plan_backend_names(
            plans, "Cannot take one calibration snapshot for plans on multiple IBM backends"
        )
        backend = next(
            (plan.backend for plan in plans.values() if getattr(plan, "backend", None) is not None),
            None,
        )
        if backend is None:
            return None
        qubits = sorted(
            {int(qubit) for plan in plans.values() for qubit in getattr(plan, "physical_qubits", ())}
        )
        try:
            return calibration_snapshot(backend, qubits)
        except Exception as exc:  # noqa: BLE001 - calibration is informative, never fatal
            return {"error": f"{type(exc).__name__}: {exc}"}

    def submit_for_run(
        self,
        bundle: CircuitBundle,
        basis: str,
        plan: Any = None,
        *,
        on_job: Callable[[ExecutionJob], None] | None = None,
    ) -> ExecutionJob:
        plan = self.compile(bundle, basis) if plan is None else plan
        return self.submit_plan(bundle, plan, on_job=on_job)

    @classmethod
    def from_manifest(
        cls,
        manifest: Any,
        *,
        profile: str | None = None,
        instance: str | None = None,
    ) -> IBMRuntimeExecutor:
        return cls(
            backend=manifest.backend,
            shots=manifest.shots,
            profile=profile or manifest.account.get("profile"),
            instance=instance or manifest.account.get("instance"),
        )

    @classmethod
    def fetch_job_record_with(
        cls,
        retriever: Any,
        run: Any,
        record: Any,
        bundle: CircuitBundle,
    ) -> tuple[str, CircuitExecution | None, float | None]:
        if len(record.job_ids) != 1:
            raise ValueError(
                f"IBM basis {record.basis!r} should have one job id, found {record.job_ids}."
            )
        jobs, statuses = look_up_jobs(retriever, record)
        raw, status = jobs[0], statuses[0]  # one job per basis
        if raw is None or status != "DONE":
            return status, None, None
        usage = usage_seconds(raw)
        try:
            transpiled = run.load_circuits(record.basis, "transpiled")
            results = raw.result()
            metadata: dict[str, Any] = {"usage_seconds": usage}
            calibration = record.metadata.get("readout_calibration")
            if calibration:
                metadata["readout_calibration"] = readout_calibration_payload(results, calibration)
            execution = execution_from_sampler_result(
                results[0],
                bundle=bundle,
                basis=record.basis,
                measured=run.load_circuits(record.basis, "measured")[0],
                compiled=transpiled[0] if transpiled else None,
                backend_name=run.manifest.backend,
                job_id=record.job_ids[0],
                metadata=metadata,
            )
        except Exception as exc:  # noqa: BLE001 - the job is done; only its results are missing
            record.metadata["error"] = f"{type(exc).__name__}: {exc}"
            return status, None, None
        return status, execution, usage


def _require_saved_account(service_class: Any, profile: str | None) -> None:
    """Raise ``ValueError`` unless a saved IBM account (or ``profile``) exists on disk."""

    saved_accounts = getattr(service_class, "saved_accounts", None)
    if not callable(saved_accounts):
        return
    try:
        accounts = saved_accounts(name=profile) if profile else saved_accounts()
    except Exception:  # noqa: BLE001 - AccountNotFoundError and friends mean "missing"
        accounts = {}
    if not accounts:
        which = f"profile {profile!r}" if profile else "default IBM account"
        raise ValueError(
            f"No saved {which} found. IBM devices need a saved profile even for a dry run "
            "(the device target comes from IBM Quantum). Save it once, outside this repository: "
            "`gauge-ite configure ibm --profile NAME` or "
            "QiskitRuntimeService.save_account(token=..., name=NAME); then pass --profile NAME."
        )


def _validated_layout(layout: Sequence[int] | None) -> tuple[int, ...] | None:
    if layout is None:
        return None
    if isinstance(layout, (str, bytes)) or not isinstance(layout, Iterable):
        raise ValueError("initial_layout must be a sequence of physical qubit indices.")
    values = []
    for qubit in layout:
        if isinstance(qubit, bool) or int(qubit) != qubit or int(qubit) < 0:
            raise ValueError(
                f"initial_layout entries must be non-negative integers; got {qubit!r}."
            )
        values.append(int(qubit))
    if len(set(values)) != len(values):
        raise ValueError(f"initial_layout must not repeat physical qubits: {values}.")
    if not values:
        raise ValueError("initial_layout must not be empty.")
    return tuple(values)


def _checked_sampler_options(options: Mapping[str, Any] | None) -> dict[str, Any] | None:
    """Plain copy of ``sampler_options`` with a valid simulator seed; ``None`` if empty."""

    if not options:
        return None
    plain = _plain_mapping(options)
    simulator = plain.get("simulator")
    if isinstance(simulator, dict) and "seed_simulator" in simulator:
        simulator["seed_simulator"] = check_seed(simulator["seed_simulator"], "seed_simulator")
    return plain


def _plain_mapping(value: Any) -> Any:
    """Deep-copy mappings into plain dicts (read-only proxies are not accepted by pydantic)."""

    if isinstance(value, Mapping):
        return {str(key): _plain_mapping(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_plain_mapping(item) for item in value]
    return value
