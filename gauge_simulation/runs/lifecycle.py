"""Run lifecycle: creation, circuit storage, submission, status refresh and fetching."""

from __future__ import annotations

from collections.abc import Callable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass, replace
from datetime import datetime, timezone
from itertools import count
import json
from pathlib import Path
from typing import Any
import uuid
import warnings

from qiskit import QuantumCircuit, qpy

from ..circuits import CircuitBundle, add_final_measurements
from ..execution import CircuitExecution
from ..executors.base import (
    _FINAL_FAILURE_STATES,
    ExecutionJob,
    check_basis,
    combine_job_statuses,
    look_up_jobs,
)
from ..workflows import bundle_description, circuit_resources, environment_report, lattice_label
from ._json import _clean, _safe_name, _utc_now, _write_json, lock_run_dir
from .manifest import (
    ACCEPTED,
    DONE,
    INCOMPLETE,
    MANIFEST_NAME,
    SUBMITTING,
    JobRecord,
    Run,
    RunManifest,
    _as_run,
    _circuit_file,
    _protocol_dict,
    _read_circuits,
    git_info,
    model_description,
    rebuild_bundle,
)


def _hook(executor: Any, name: str) -> Callable[..., Any] | None:
    hook = getattr(executor, name, None)
    return hook if callable(hook) else None


def executor_options(executor: Any) -> dict[str, Any]:
    """Provider-specific executor settings worth recording (never credentials)."""

    run_options = _hook(executor, "run_options")
    return _clean(run_options()) if run_options is not None else {}


# ------------------------------------------------------------ plan helpers
def _plan_circuits(plan: Any) -> dict[str, list[QuantumCircuit]]:
    """Circuits of a compile plan, per stage of ``CIRCUIT_STAGES``."""

    instances = getattr(plan, "instances", None)  # IonQPlan: one CompiledPlan per input instance
    plans = [plan] if instances is None else instances
    return {
        "measured": [item.measured_circuit for item in plans],
        "transpiled": [item.transpiled_circuit for item in plans],
        "readout_calibration": list(getattr(plan, "calibration_circuits", ())),
    }


def _save_circuits(
    run_path: Path, name: str, circuits: Mapping[str, Sequence[QuantumCircuit]]
) -> None:
    """Write ``circuits/<name>_<stage>.qpy`` and a drawing for every stage with circuits."""

    (run_path / "circuits").mkdir(parents=True, exist_ok=True)
    for stage, items in circuits.items():
        if not items:
            continue
        path = _circuit_file(run_path, name, stage)
        header = f"# {len(items)} circuit(s); drawing of circuit 0\n"
        drawing = str(items[0].draw(output="text", fold=160))
        path.with_suffix(".txt").write_text(header + drawing + "\n", encoding="utf-8")
        partial = path.with_suffix(".tmp")  # an interrupted write leaves no unreadable .qpy
        with partial.open("wb") as handle:
            qpy.dump(list(items), handle)
        partial.replace(path)


def _local_backend(executor: Any, plans: Mapping[str, Any]) -> bool:
    is_local_run = _hook(executor, "is_local_run")
    return bool(is_local_run(plans)) if is_local_run is not None else False


def _calibration(executor: Any, plans: Mapping[str, Any]) -> dict[str, Any] | None:
    run_calibration = _hook(executor, "run_calibration")
    return run_calibration(plans) if run_calibration is not None else None


def _default_run_id(provider: str, backend: str, bundle: CircuitBundle) -> str:
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    label = lattice_label(bundle.spec.lattice)
    return _safe_name(f"{stamp}-{provider}-{backend}-{label}-{uuid.uuid4().hex[:6]}")


# --------------------------------------------------------------- creation
def _compile_plans(
    bundle: CircuitBundle,
    executor: Any,
    bases: tuple[str, ...],
    plans: Mapping[str, Any] | None,
) -> dict[str, Any]:
    """Given plans, plus ``executor.compile`` for the other bases when it exists."""

    compile_for_run = _hook(executor, "compile_for_run")
    if compile_for_run is not None:
        return dict(compile_for_run(bundle, bases, plans))
    compiled: dict[str, Any] = dict(plans or {})
    compile_plan = getattr(executor, "compile", None)
    for basis in bases:
        if basis not in compiled and callable(compile_plan):
            compiled[basis] = compile_plan(bundle, basis)
    return compiled


def _run_backend(executor: Any, compiled: Mapping[str, Any], bases: tuple[str, ...]) -> str:
    """Backend of the first compiled plan, else the executor's backend."""

    first_plan = next((compiled[basis] for basis in bases if basis in compiled), None)
    if first_plan is not None:
        return str(first_plan.backend_name)
    from ..executors.base import backend_name

    return backend_name(getattr(executor, "backend", executor))


def _new_run_directory(root: str | Path, run_id: str) -> Path:
    path = Path(root) / _safe_name(run_id)
    if path.exists():
        raise FileExistsError(f"Run directory {path} already exists; choose another run_id.")
    path.mkdir(parents=True)
    return path


def _save_basis_circuits(
    path: Path, bundle: CircuitBundle, basis: str, plan: Any
) -> dict[str, Any]:
    """Write one basis's circuits under ``path/circuits``; return its compile statistics."""

    if plan is not None:
        _save_circuits(path, basis, _plan_circuits(plan))
        return plan.to_dict()
    measured = add_final_measurements(bundle, basis)
    _save_circuits(path, basis, {"measured": [measured]})
    return circuit_resources(measured, "measured")


def _input_strategy(executor: Any, bundle: CircuitBundle) -> Any:
    input_strategy = getattr(executor, "input_strategy", None)
    if callable(input_strategy):
        return input_strategy(bundle)
    return getattr(bundle, "input_strategy", None) or bundle.protocol.input_mode


def _bundle_info(bundle: CircuitBundle) -> dict[str, Any]:
    """:func:`bundle_description`, plus the heavy-hex embedding and gate order if any."""

    info = bundle_description(bundle)
    metadata = bundle.circuit.metadata or {}
    embedding = metadata.get("heavy_hex_embedding")
    if embedding is not None:
        info["heavy_hex_embedding"] = embedding
        info["heavy_hex_gate_order"] = metadata["gate_order"]
    return info


def create_run(
    bundle: CircuitBundle,
    executor: Any,
    *,
    bases: Sequence[str] = ("z", "x"),
    root: str | Path = "runs",
    run_id: str | None = None,
    plans: Mapping[str, Any] | None = None,
    predictions: Any = None,
    include_calibration: bool = True,
    notes: str | None = None,
) -> Run:
    """Compile every basis offline and write a new run directory; submits nothing.

    ``plans`` may supply compile plans per basis; otherwise
    ``executor.compile(bundle, basis)`` is used when the executor has it
    (IBM, IonQ).  Executors without ``compile`` (Aer) get measured circuits
    only.  ``predictions`` (any JSON-serialisable value) is stored in
    ``predictions.json``.  The directory must not exist yet.
    """

    unique_bases = tuple(dict.fromkeys(check_basis(basis) for basis in bases))
    if not unique_bases:
        raise ValueError("bases must name at least one measurement basis.")
    compiled = _compile_plans(bundle, executor, unique_bases, plans)
    provider = str(getattr(executor, "provider", "unknown"))
    backend = _run_backend(executor, compiled, unique_bases)
    path = _new_run_directory(root, run_id or _default_run_id(provider, backend, bundle))
    compile_stats = {
        basis: _save_basis_circuits(path, bundle, basis, compiled.get(basis))
        for basis in unique_bases
    }
    if predictions is not None:
        _write_json(path / "predictions.json", _clean(predictions))

    strategy = _input_strategy(executor, bundle)
    environment = environment_report(backend)
    bundle_info = _bundle_info(bundle)
    sampler_options = getattr(executor, "sampler_options", None)
    manifest = RunManifest(
        run_id=path.name,
        created_utc=_utc_now(),
        provider=provider,
        backend=backend,
        shots=int(getattr(executor, "shots")),
        bases=unique_bases,
        optimization_level=getattr(executor, "optimization_level", None),
        seed=getattr(executor, "seed", None),
        local_backend=_local_backend(executor, compiled),
        git=git_info(),
        package_version=environment["packages"].get("gauge_simulation"),
        environment=environment,
        account={
            "profile": getattr(executor, "profile", None),
            "instance": getattr(executor, "instance", None),
        },
        provider_options=executor_options(executor),
        sampler_options=None if sampler_options is None else dict(sampler_options),
        input_strategy=strategy,
        model=model_description(bundle.spec),
        protocol=_protocol_dict(bundle.protocol),
        bundle=bundle_info,
        calibration=_calibration(executor, compiled) if include_calibration else None,
        compile_stats=compile_stats,
        notes=notes,
    )
    run = Run(path=path, manifest=manifest, plans=compiled)
    run.save()
    return run


def load_run(path: str | Path) -> Run:
    """Read a run directory (or its ``manifest.json``)."""

    path = Path(path)
    if path.is_file():
        path = path.parent
    manifest_path = path / MANIFEST_NAME
    if not manifest_path.exists():
        raise FileNotFoundError(f"{manifest_path} does not exist; not a run directory.")
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    return Run(path=path, manifest=RunManifest.from_dict(data))


# --------------------------------------------------------- submit / fetch
def _job_status(job: ExecutionJob, known: str = "SUBMITTED") -> str:
    """Status of an accepted job, or the last ``known`` one if the provider cannot be reached."""

    try:
        return job.status()
    except Exception:  # noqa: BLE001 - status needs the network for remote jobs
        return known


def _record_jobs_unlocked(
    run: Run,
    jobs: Mapping[str, ExecutionJob],
    *,
    submitted_utc: str | None = None,
    status: str | None = None,
) -> Run:
    records = {record.basis: record for record in run.manifest.jobs}
    stamp = submitted_utc or _utc_now()
    for basis, job in jobs.items():
        basis = check_basis(basis)
        metadata = dict(job.metadata)
        shots = metadata.get("shots")
        if shots is None and "instance_shots" in metadata:
            shots = sum(int(value) for value in metadata["instance_shots"])
        job_ids = tuple(job.job_ids)
        previous = records.get(basis)
        known = "SUBMITTED"
        if previous is not None:
            if previous.job_ids == job_ids:
                known = previous.status
            replaced = list(previous.metadata.get("replaced_job_ids", ()))
            replaced += [
                job_id
                for job_id in previous.job_ids
                if job_id and job_id not in job_ids and job_id not in replaced
            ]
            if replaced:
                metadata["replaced_job_ids"] = replaced
        records[basis] = JobRecord(
            basis=basis,
            job_ids=job_ids,
            status=status or _job_status(job, known),
            submitted_utc=stamp,
            shots=int(shots) if shots is not None else run.manifest.shots,
            metadata=metadata,
        )
    order = list(run.manifest.bases) + sorted(set(records) - set(run.manifest.bases))
    run.manifest = replace(
        run.manifest, jobs=tuple(records[basis] for basis in order if basis in records)
    )
    run.save()
    return run


def _set_job_record_unlocked(run: Run, basis: str, new: JobRecord | None) -> None:
    records = {record.basis: record for record in run.manifest.jobs}
    if new is None:
        records.pop(basis, None)
    else:
        records[basis] = new
    order = list(run.manifest.bases) + sorted(set(records) - set(run.manifest.bases))
    run.manifest = replace(
        run.manifest, jobs=tuple(records[name] for name in order if name in records)
    )
    run.save()


def record_jobs(
    run: Run,
    jobs: Mapping[str, ExecutionJob],
    *,
    submitted_utc: str | None = None,
    status: str | None = None,
) -> Run:
    """Store job ids, status, shots and re-fetch metadata of submitted jobs.

    Acquires the run-directory lock and reloads ``manifest.json`` before writing.
    ``status`` overrides the status the jobs report (:func:`submit_run` records
    ``"SUBMITTING"`` before sending a job and ``"INCOMPLETE"`` while a multi-job
    basis is still being submitted).  When a basis already had other jobs, their
    ids stay in ``metadata["replaced_job_ids"]``.  A job submitted by hand must have
    run the circuits the run was created with: its counts are analysed with them, and
    with the readout errors of then, unless ``job.metadata["calibration_snapshot"]`` has
    its own (``executor.run_calibration({basis: plan})``).
    """

    with lock_run_dir(run.path):
        run.reload()
        return _record_jobs_unlocked(run, jobs, submitted_utc=submitted_utc, status=status)


def _has_live_job(record: JobRecord | None) -> bool:
    """Whether the provider accepted a job of the basis that is not known to have failed."""

    return record is not None and any(
        job_id and status not in _FINAL_FAILURE_STATES for job_id, status in record.slots()
    )


def _submission_plan(
    run: Run, basis: str, resubmit: set[str], rerun: set[str] = frozenset()
) -> tuple[bool, list[int] | None]:
    """Return ``(submit, group_indices)`` for ``basis``; refuse uncertain outcomes.

    ``group_indices`` is ``None`` for a first submission or a ``rerun``, else the
    sorted job slots to retry while keeping already-live or completed jobs (``[0]``
    for a single-job basis).  ``resubmit`` retries only the jobs that failed, were
    never sent or got no answer, never another one whose id is saved, so repeating
    the same request is a no-op once they are live; ``rerun`` submits the whole
    basis again.  While a rerun is unconfirmed, no job of the basis is sent without
    one of the two: the provider may already run the same job as part of the rerun.
    """

    record = run.manifest.job(basis)
    if record is None or run.manifest.local_backend or basis in rerun:
        return True, None
    slots = record.slots()
    unconfirmed = record.metadata.get("unconfirmed_rerun")
    needs_a_job = any(not job_id or state in _FINAL_FAILURE_STATES for job_id, state in slots)
    if unconfirmed and needs_a_job and basis not in resubmit:
        raise ValueError(
            f"Basis {basis!r} of run {run.run_id!r} has a failed or missing job, but its rerun of "
            f"{unconfirmed.get('submitted_utc')} got no answer. The provider may have accepted "
            f"that rerun; check with the provider, then pass resubmit=[{basis!r}] to submit only "
            f"the failed or missing jobs, or rerun=[{basis!r}] to submit the whole basis again."
        )
    if len(slots) == 1:
        if basis in resubmit:
            ((job_id, status),) = slots
            return not (job_id and status in ACCEPTED), [0]
        if record.status in (SUBMITTING, INCOMPLETE):
            raise ValueError(
                f"Basis {basis!r} of run {run.run_id!r} has an uncertain submission status "
                f"({record.status}). The provider may already have accepted the job; check "
                f"with the provider, then pass resubmit=[{basis!r}] to submit it again."
            )
        return record.status in _FINAL_FAILURE_STATES, [0]

    confirmed_retry: list[int] = []
    uncertain: list[int] = []
    kept_ids: list[str] = []
    for index, (job_id, state) in enumerate(slots):
        if job_id and state in ACCEPTED:
            kept_ids.append(job_id)
        elif (not job_id and state == "NOT_SUBMITTED") or (
            job_id and state in _FINAL_FAILURE_STATES
        ):
            confirmed_retry.append(index)
        else:
            uncertain.append(index)

    if basis not in resubmit:
        if uncertain:
            kept = f" (keeping accepted job(s) {', '.join(kept_ids)})" if kept_ids else ""
            raise ValueError(
                f"Basis {basis!r} of run {run.run_id!r} has job group(s) with uncertain status "
                f"at index {uncertain}{kept}. Retrying automatically could duplicate a paid job. "
                f"Run refresh_status or check the provider, then pass resubmit=[{basis!r}] to "
                "submit only the missing, failed, or uncertain groups."
            )
        if confirmed_retry:
            return True, confirmed_retry
        return False, None

    unknown = [slots[index][0] for index in uncertain if slots[index][0]]
    if unknown:
        raise ValueError(
            f"Basis {basis!r} of run {run.run_id!r} has a failed job, but it was not saved which "
            f"of {', '.join(unknown)} it is, and the others may be running or done. Run "
            f"refresh_status first, or pass rerun=[{basis!r}] to submit the whole basis again."
        )
    targets = sorted(set(confirmed_retry) | set(uncertain))
    return (True, targets) if targets else (False, None)


def _executor_settings(executor: Any) -> dict[str, Any]:
    """``executor.run_settings()`` as a manifest stores it; empty without the hook."""

    run_settings = _hook(executor, "run_settings")
    return _clean(run_settings()) if run_settings is not None else {}


def _created_settings(manifest: RunManifest) -> dict[str, Any]:
    """Settings the run was created (and dry-run) with, under the names of ``run_settings``."""

    return {
        "backend": manifest.backend,
        "shots": manifest.shots,
        "seed": manifest.seed,
        "optimization_level": manifest.optimization_level,
        "sampler_options": manifest.sampler_options,
        **manifest.provider_options,
    }


def _saved_settings(run: Run, basis: str) -> dict[str, Any]:
    """Settings the next job of ``basis`` must keep.

    Those the run was created with, then the last job's own: they differ after a
    ``rerun`` with another executor.
    """

    saved = _created_settings(run.manifest)
    record = run.manifest.job(basis)
    if record is not None:
        if record.shots is not None:
            saved["shots"] = record.shots
        saved.update(record.metadata.get("run_settings") or {})
    return saved


def _with_saved_settings(run: Run, executor: Any, basis: str) -> Any:
    """Executor that sends ``basis`` with the settings saved in the run directory.

    ``executor`` provides the account and the submission lock. Raises ``ValueError``,
    before anything is sent, when the saved settings cannot be kept, and for a run
    without any job yet when they differ: its first submission should be the run that
    was reviewed.
    """

    record = run.manifest.job(basis)
    restore = _hook(executor, "with_run_settings")
    if restore is not None and record is not None and not record.metadata.get("run_settings"):
        raise ValueError(
            f"Basis {basis!r} of run {run.run_id!r} cannot be retried: its record does not store "
            "the settings its job ran with, so the retry could differ from the other bases. Pass "
            f"rerun=[{basis!r}] to submit the whole basis with this executor's settings."
        )
    saved = _saved_settings(run, basis)
    current = _executor_settings(executor)
    restored = executor if restore is None else restore(saved)
    kept = saved if restore is None else _executor_settings(restored)
    differences = ", ".join(
        f"{name}={kept[name]!r} (this executor: {value!r})"
        for name, value in current.items()
        if name in kept and kept[name] != value
    )
    if not differences:
        return executor
    if restore is None or not run.manifest.jobs:
        bases = [basis] if run.manifest.jobs else list(run.manifest.bases)
        raise ValueError(
            f"Run {run.run_id!r} was saved with other settings: {differences}. Nothing was "
            "submitted. Use an executor with the saved settings, or pass "
            f"rerun={bases!r} to submit with this executor's settings."
        )
    warnings.warn(
        f"Basis {basis!r} of run {run.run_id!r} keeps its saved settings: {differences}. Pass "
        f"rerun=[{basis!r}] to submit the whole basis with this executor's settings.",
        stacklevel=5,  # the caller of submit_run
    )
    return restored


def _sending_executors(
    run: Run, executor: Any, bases: Sequence[str], rerun: set[str]
) -> dict[str, Any]:
    """The executor that submits each of ``bases``.

    ``executor`` itself for a ``rerun`` and for local runs (which submit every basis
    again), else one with the saved settings.
    """

    provider = getattr(executor, "provider", None)
    if provider is not None and provider != run.manifest.provider:
        raise ValueError(
            f"Run {run.run_id!r} was created for provider {run.manifest.provider!r}, but this "
            f"executor submits to {provider!r}."
        )
    chosen: dict[str, Any] = {}
    for basis in bases:
        as_given = run.manifest.local_backend or basis in rerun
        chosen[basis] = executor if as_given else _with_saved_settings(run, executor, basis)
    return chosen


def _attempt(run: Run, basis: str, settings: Mapping[str, Any]) -> ExecutionJob:
    """The job of ``basis`` before the provider is called: its settings, but no id yet."""

    metadata: dict[str, Any] = {"basis": basis, "shots": settings.get("shots", run.manifest.shots)}
    if settings:
        metadata["run_settings"] = {"backend": run.manifest.backend, **settings}
    return ExecutionJob(
        provider=run.manifest.provider,
        backend=run.manifest.backend,
        raw_job=None,
        job_ids=(),
        loader=lambda _raw: _raw,
        metadata=metadata,
    )


def _progress_status(job: ExecutionJob) -> str:
    """Status of a submission snapshot, decided without asking the provider."""

    ids = tuple(job.job_ids)
    statuses = job.metadata.get("job_statuses")
    normalized = (
        [str(value).upper() for value in statuses]
        if isinstance(statuses, list) and len(statuses) == len(ids)
        else []
    )
    if (
        not ids
        or any(not job_id for job_id in ids)
        or any(state in (SUBMITTING, "NOT_SUBMITTED") for state in normalized)
    ):
        return INCOMPLETE if len(ids) > 1 else SUBMITTING
    return combine_job_statuses(normalized) if normalized else "SUBMITTED"


def _final_submitted_status(run: Run, job: ExecutionJob) -> str:
    statuses = job.metadata.get("job_statuses")
    if isinstance(statuses, list) and len(statuses) == len(job.job_ids) and len(job.job_ids) > 1:
        normalized = [str(value).upper() for value in statuses]
        if any(not job_id for job_id in job.job_ids) or any(
            state in (SUBMITTING, "NOT_SUBMITTED") for state in normalized
        ):
            return INCOMPLETE
        return combine_job_statuses(normalized)
    if not run.manifest.local_backend and (
        not job.job_ids or any(not job_id for job_id in job.job_ids)
    ):
        return SUBMITTING
    return _job_status(job)


def _submission_plans(
    run: Run, bundle: CircuitBundle, senders: Mapping[str, Any]
) -> dict[str, Any]:
    """Compiled plans of the bases that ``senders`` submit whole, checked before sending.

    A loaded run has no compiled plans: executors with ``compile_for_saved_run`` compile
    them for the run's own backend (never a newly selected one) and refuse a mismatched
    executor. This session's plans are reused only by an executor with the settings the
    run was created with, so a job always matches the settings recorded for it.
    """

    created = _created_settings(run.manifest)
    chosen: dict[str, Any] = {}
    for basis, sender in senders.items():
        settings = _executor_settings(sender)
        as_created = all(created.get(name) == value for name, value in settings.items())
        plans = {basis: run.plans[basis]} if as_created and basis in run.plans else {}
        compile_saved = _hook(sender, "compile_for_saved_run")
        if compile_saved is not None:
            plans = compile_saved(
                bundle,
                (basis,),
                plans,
                run_backend=run.manifest.backend,
                local_backend=run.manifest.local_backend,
                compile_stats=run.manifest.compile_stats,
            )
        if as_created:
            run.plans.update(plans)
        chosen.update(plans)
    return chosen


def _store_circuits(run_path: Path, basis: str, plan: Any) -> str:
    """Name, in ``circuits/``, of the files with the circuits of ``plan``; written if new.

    ``basis`` for those the run was created with, else ``<basis>_2``, ``<basis>_3``, ...:
    the circuits of an earlier job are never overwritten.
    """

    circuits = _plan_circuits(plan)
    for number in count(1):
        name = basis if number == 1 else f"{basis}_{number}"
        stored = {stage: _read_circuits(_circuit_file(run_path, name, stage)) for stage in circuits}
        if stored == circuits:
            break
        if not any(stored.values()):
            _save_circuits(run_path, name, circuits)
            break
    return name


def _covers(stored: Mapping[str, Any], current: Mapping[str, Any]) -> bool:
    """Whether the calibration snapshot ``stored`` has every value of ``current``."""

    return stored.get("readout_model") == current.get("readout_model") and all(
        row in (stored.get(table) or ())
        for table in ("qubits", "two_qubit_gates")
        for row in current.get(table) or ()
    )


@dataclass(frozen=True)
class _Submission:
    """One basis that :func:`submit_run` sends, after every check."""

    basis: str
    executor: Any  # the one whose settings the job runs with
    plan: Any  # compiled circuits; None if the executor compiles them when it sends them
    groups: list[int] | None  # job slots to repeat; None for the whole basis


def _circuit_details(run: Run, item: _Submission) -> dict[str, Any]:
    """What the record of a job must say about its circuits, saved before it is sent.

    The name of their files, unless they are those the run was created with. If the run has
    a calibration snapshot, also one of the qubits they use, unless the run's has the same
    values for them: an emulator with other readout errors can have the same name, and a
    device can have been calibrated again. If the values could not be read now, the snapshot
    has only the ``error``, so the analysis does not take the run's for them.
    """

    details: dict[str, Any] = {}
    plans = {} if item.plan is None else {item.basis: item.plan}
    for basis, plan in plans.items():
        if (name := _store_circuits(run.path, basis, plan)) != basis:
            details["circuit_files"] = name
    stored = run.manifest.calibration
    if stored is not None:
        current = _clean(_calibration(item.executor, plans)) or {
            "error": "The executor gave no calibration."
        }
        if details or not current.get("qubits") or not _covers(stored, current):
            details["calibration_snapshot"] = current
    return details


def _checked_submissions(
    run: Run, executor: Any, bundle: CircuitBundle, resubmit: set[str], rerun: set[str]
) -> list[_Submission]:
    """What :func:`submit_run` has to send, after checking the settings, device and circuits.

    Sends and writes nothing, so a basis that cannot be sent stops the call before the job of
    another one is.
    """

    can_resume = _hook(executor, "resume_for_run") is not None
    groups: dict[str, list[int] | None] = {}
    for basis in run.manifest.bases:
        should_submit, retry_groups = _submission_plan(run, basis, resubmit, rerun)
        if not should_submit:
            continue
        if retry_groups is not None and not can_resume:
            if len(run.manifest.job(basis).slots()) > 1:
                raise ValueError(
                    f"Executor {type(executor).__name__!r} does not support resuming "
                    f"individual job groups for basis {basis!r}."
                )
            retry_groups = None  # one job per basis: send the whole basis again
        groups[basis] = retry_groups
    senders = _sending_executors(run, executor, list(groups), rerun)
    whole = {basis: sender for basis, sender in senders.items() if groups[basis] is None}
    plans = _submission_plans(run, bundle, whole)
    for basis, sender in senders.items():
        check = _hook(sender, "check_for_run")
        if check is not None:
            record = None if basis in whole else run.manifest.job(basis)
            check(bundle, basis, plans.get(basis), record=record)
    return [
        _Submission(basis, senders[basis], plans.get(basis), retry_groups)
        for basis, retry_groups in groups.items()
    ]


def check_submission(run: Run, executor: Any, bundle: CircuitBundle) -> None:
    """Raise what :func:`submit_run` would raise before it sends a job; sends nothing."""

    with lock_run_dir(run.path):
        run.reload()
        _checked_submissions(run, executor, bundle, set(), set())


def _submit_basis(
    executor: Any,
    bundle: CircuitBundle,
    basis: str,
    plan: Any,
    save_progress: Callable[[ExecutionJob], None],
) -> ExecutionJob:
    """Submit one basis; progress snapshots are persisted via ``save_progress``."""

    submit_for_run = getattr(executor, "submit_for_run", None)
    if callable(submit_for_run):
        return submit_for_run(bundle, basis, plan, on_job=save_progress)
    submit_plan = getattr(executor, "submit_plan", None)
    if plan is not None and callable(submit_plan) and getattr(plan, "instances", None) is None:
        return submit_plan(bundle, plan)
    return executor.submit(bundle, basis)


def _send(run: Run, item: _Submission, bundle: CircuitBundle) -> ExecutionJob:
    """Submit one basis; every step is saved, so an interrupted call leaves a record of it."""

    basis, sender = item.basis, item.executor
    previous = run.manifest.job(basis)
    keep = _has_live_job(previous)
    details: dict[str, Any] | None = None

    def save(job: ExecutionJob, status: str | None = None) -> None:
        nonlocal details
        if details is None:  # right before the job is sent: the last check can read new values
            details = _circuit_details(run, item)
        job.metadata.update(details)
        if any(job.job_ids) or not keep:
            _record_jobs_unlocked(run, {basis: job}, status=status or _progress_status(job))
            return
        # The earlier jobs and their results stay until the provider accepts one of the rerun.
        attempt = {"submitted_utc": _utc_now(), **job.metadata}
        metadata = {**previous.metadata, "unconfirmed_rerun": attempt}
        _set_job_record_unlocked(run, basis, replace(previous, metadata=metadata))

    if item.groups is not None:
        job = sender.resume_for_run(bundle, basis, previous, item.groups, on_job=save)
    else:
        # The others call ``save`` themselves, after their last check: a refusal leaves no trace.
        reports = getattr(sender, "reports_attempts", False)
        save_first = not reports and not run.manifest.local_backend
        if save_first:
            save(_attempt(run, basis, _executor_settings(sender)))
        try:
            job = _submit_basis(sender, bundle, basis, item.plan, save)
        except PermissionError:  # the submission lock: nothing was sent
            if save_first:
                _set_job_record_unlocked(run, basis, previous)
            raise
    # Save the accepted ids before asking the provider for their status, so an
    # interrupted status lookup leaves a job that can be retrieved.
    save(job)
    save(job, _final_submitted_status(run, job))
    return job


def submit_run(
    run: Run,
    executor: Any,
    bundle: CircuitBundle,
    *,
    resubmit: Sequence[str] = (),
    rerun: Sequence[str] = (),
) -> dict[str, ExecutionJob]:
    """Submit the bases of ``run`` that need a job; lock and persist before sending.

    Acquires the run-directory lock and reloads ``manifest.json`` before
    deciding what to submit, so concurrent sessions cannot submit the same
    remote basis twice.  Right before each job is sent, the attempt is written to
    ``manifest.json`` (``"SUBMITTING"`` for a single-job basis, or
    ``"INCOMPLETE"`` with per-slot ``metadata["job_statuses"]`` for multi-job
    IonQ bases); if a call times out after the provider accepts it, automatic
    retries are refused until the outcome is checked and the basis is named in
    ``resubmit``.

    On a remote backend, live or completed jobs are preserved.  Single-job bases
    whose status is ``ERROR``, ``CANCELLED``, or ``FAILED`` are submitted again.
    Multi-job bases (IonQ) resume only confirmed missing (``NOT_SUBMITTED``) or
    failed groups while keeping completed/running jobs, original groupings, and
    per-group seeds; a group that was sent without an answer (``SUBMITTING``)
    blocks the automatic retry.  Passing ``resubmit=[basis]`` resubmits only the
    job(s) of a basis that failed, were never sent or got no answer.  Any other
    job whose id is saved was accepted by the provider and is not sent again, so
    repeating the same call submits nothing.  ``rerun=[basis]`` submits the whole
    basis again even when its jobs are live or done.  These jobs and their results
    stay in use until the provider accepts a job of the rerun; an attempt that got
    no answer is saved in ``metadata["unconfirmed_rerun"]``, and until the basis is
    named in ``resubmit`` or ``rerun`` none of its failed or missing jobs is sent.
    Replaced job ids stay in ``metadata["replaced_job_ids"]``.
    Local runs submit every basis: their results live only in this session.

    The run directory decides the settings of its jobs (shots, seeds, input
    instances, noise model, error mitigation, compile and sampler options), so the
    bases of a run stay comparable; ``executor`` provides the account and the
    submission lock.  A retry, automatic or through ``resubmit``, repeats the
    settings of the job it replaces, and a basis without a job uses those the run
    was created with; a warning lists what differs from ``executor``.  Only
    ``rerun`` and local runs use the settings of ``executor``.  A
    :class:`ValueError` is raised, before anything is sent for any basis, for another
    provider, for another IBM or IonQ backend, for a job record without its settings,
    for settings the executor cannot restore, and for a run without any job yet when
    the settings of ``executor`` differ.

    IBM plans recorded by :func:`create_run` in this session are submitted
    as compiled (``submit_plan``), unless the job runs with other settings
    (``rerun``), a coupler or qubit that they use broke since, or ``executor`` was
    given another local backend object: then they are compiled again.  Other
    executors resubmit from the bundle (IonQ recompiles for the real backend with
    the same seeded instances).  Compiled circuits that differ from the stored ones
    are saved before the job is sent, and its record names them
    (:meth:`Run.circuit_path`).
    The executor's submission lock applies.  Returns the jobs this call submitted.
    """

    again = {check_basis(basis) for basis in resubmit}
    whole = {check_basis(basis) for basis in rerun}
    jobs: dict[str, ExecutionJob] = {}
    with lock_run_dir(run.path):
        run.reload()
        for option, names in (("resubmit", again), ("rerun", whole)):
            unknown = sorted(names - set(run.manifest.bases))
            if unknown:
                raise ValueError(
                    f"{option} names bases that run {run.run_id!r} does not have: {unknown}"
                )
        items = _checked_submissions(run, executor, bundle, again, whole)
        for item in items:  # a file that cannot be read or written stops the call before any job
            _circuit_details(run, item)
        for item in items:
            jobs[item.basis] = _send(run, item, bundle)
    return jobs


@contextmanager
def note_sent_jobs(runs: Sequence[Run]) -> Iterator[None]:
    """Add the jobs of ``runs`` that were already sent to an exception that stops the block.

    For a command that creates runs and submits them: repeated, it would create new ones and
    send, and pay for, the same jobs again.
    """

    try:
        yield
    except BaseException as exc:
        sent = {
            run.path: ", ".join(f"{record.basis} {record.status}" for record in run.manifest.jobs)
            for run in runs
            if not run.manifest.local_backend
        }
        if any(sent.values()):
            listed = "".join(f"\n  {path}: {jobs or 'none'}" for path, jobs in sent.items())
            exc.add_note(
                "Jobs that were sent before this error (SUBMITTING or INCOMPLETE: perhaps):"
                f"{listed}\nDo not repeat the command: it could send these jobs again. "
                "Run.load(folder).submit(executor) sends only what is missing. If a job was "
                "perhaps sent, it stops and says how to go on."
            )
        raise


def write_counts(run: Run, execution: CircuitExecution) -> Path:
    """Store an execution's canonical counts in ``counts/<basis>.json``."""

    path = run.counts_path(execution.basis)
    _write_json(
        path,
        {
            "basis": execution.basis,
            "provider": execution.provider,
            "backend": execution.backend_name,
            "job_id": execution.job_id,
            "shots": int(sum(execution.counts.values())),
            "counts": {str(key): int(value) for key, value in sorted(execution.counts.items())},
            "register_counts": _clean(execution.register_counts),
            "metadata": _clean(execution.metadata),
        },
    )
    return path


def executor_for_run(
    manifest: RunManifest, *, profile: str | None = None, instance: str | None = None
) -> Any:
    """Executor that retrieves this run's jobs by id (submission stays locked).

    IBM uses ``profile``/``instance`` when given, else the names recorded in
    the manifest; IonQ reads ``IONQ_API_KEY`` when a job is retrieved.
    """

    from ..executors.factory import executor_for_manifest

    return executor_for_manifest(manifest, profile=profile, instance=instance)


def _error_text(exc: Exception) -> str:
    return f"{type(exc).__name__}: {exc}"


def _without_error(metadata: Mapping[str, Any]) -> dict[str, Any]:
    return {key: value for key, value in metadata.items() if key != "error"}


def _is_collected(run: Run, record: JobRecord) -> bool:
    """Whether the basis is ``DONE`` with counts of its own job ids stored."""

    return record.status == DONE and run.has_counts(record.basis)


def _pending_records(
    run: Run, jobs: Mapping[str, ExecutionJob], refetch: bool
) -> list[JobRecord]:
    """Records still to fetch; a local run must have their jobs in ``jobs``.

    A record is pending unless it is ``DONE`` with counts of its own job ids
    stored; ``INCOMPLETE`` and ``SUBMITTING`` records are never fetched.
    """

    pending = [
        record
        for record in run.manifest.jobs
        if record.status not in (INCOMPLETE, SUBMITTING)
        and (refetch or not _is_collected(run, record))
    ]
    missing_local = [record.basis for record in pending if record.basis not in jobs]
    if run.manifest.local_backend and missing_local:
        raise ValueError(
            f"Run {run.run_id!r} used a local backend; its results exist only in the "
            f"submitting session. Pass jobs= (from submit_run) for bases {missing_local}."
        )
    return pending


def _handle_job_ids(handle: ExecutionJob) -> tuple[str, ...]:
    raw_ids = getattr(handle, "job_ids", None)
    if raw_ids is not None:
        return tuple(str(value) for value in raw_ids if str(value))
    single = getattr(handle, "job_id", None)
    if single is None:
        return ()
    return tuple(part for part in str(single).split(",") if part)


def _handle_matches_record(handle: ExecutionJob, record: JobRecord) -> bool:
    recorded = tuple(job_id for job_id in record.job_ids if job_id)
    return bool(recorded) and _handle_job_ids(handle) == recorded


def _in_memory_result(run: Run, record: JobRecord, handle: ExecutionJob):
    """(status, execution or None, usage seconds) of a job from this session.

    A failed lookup or download is saved in ``record.metadata["error"]``.
    """

    local = run.manifest.local_backend
    status = record.status
    try:
        if len(record.job_ids) > 1 and callable(getattr(handle, "statuses", None)):
            statuses = [str(value).upper() for value in handle.statuses()]
            if len(statuses) == len(record.job_ids):
                record.metadata["job_statuses"] = statuses
            status = combine_job_statuses(statuses)
        else:
            status = handle.status()
    except Exception as exc:  # noqa: BLE001 - status needs the network for remote jobs
        record.metadata["error"] = _error_text(exc)
        if not local:
            return status, None, None
    if status != DONE and not local:
        return status, None, None
    try:
        execution = handle.result()
    except Exception as exc:  # noqa: BLE001 - keep other bases fetchable
        record.metadata["error"] = _error_text(exc)
        return "ERROR" if local else status, None, None  # a local job cannot be asked again
    return DONE, execution, execution.metadata.get("usage_seconds")


def _retriever(run: Run, executor: Any) -> Any:
    """``executor``, checked against the run's provider, or one built from the manifest."""

    if executor is None:
        return executor_for_run(run.manifest)
    provider = getattr(executor, "provider", None)
    if provider is not None and provider != run.manifest.provider:
        raise ValueError(
            f"Run {run.run_id!r} holds {run.manifest.provider!r} jobs; the executor is for "
            f"{provider!r}. Pass an executor for {run.manifest.provider!r}, or none to build "
            "one from the manifest."
        )
    return executor


def _retrieved_result(run: Run, record: JobRecord, executor: Any, bundle: CircuitBundle):
    """(status, execution or None, usage seconds), retrieved from the provider by job id.

    The executor's ``fetch_job_record`` decodes the jobs; an object without it
    (any object with ``retrieve_job``) is used by the built-in executor class
    of the run's provider.
    """

    fetch = _hook(executor, "fetch_job_record")
    if fetch is not None:
        return fetch(run, record, bundle)
    from ..executors.factory import executor_class_for_provider

    cls = executor_class_for_provider(run.manifest.provider)
    if cls is not None:
        return cls.fetch_job_record_with(executor, run, record, bundle)
    raise ValueError(f"Provider {run.manifest.provider!r} has no job retrieval.")


def _stored_record(
    run: Run, record: JobRecord, execution: CircuitExecution, usage: Any
) -> JobRecord:
    """Write the counts of a finished job; return its ``DONE`` record."""

    path = write_counts(run, execution)
    return replace(
        record,
        status=DONE,
        usage_seconds=record.usage_seconds if usage is None else float(usage),
        counts_path=str(path.relative_to(run.path)),
        metadata=_without_error(record.metadata),
    )


def fetch_results(
    run: Run | str | Path,
    *,
    executor: Any = None,
    jobs: Mapping[str, ExecutionJob] | None = None,
    bundle: CircuitBundle | None = None,
    refetch: bool = False,
) -> dict[str, CircuitExecution]:
    """Collect finished jobs, write ``counts/<basis>.json`` and update the manifest.

    Results come from in-memory ``jobs`` (required for local backends: Aer,
    fake IBM backends, IonQ stand-ins) or are retrieved by job id through
    ``executor.retrieve_job`` (IBM Runtime, IonQ).  Without ``executor`` one
    is built from the manifest (profile/instance names, backend); retrieval
    contacts the provider.  An executor whose ``provider`` is not the run's
    is refused, as a retrieval error.  A retrieval error keeps the last known
    status of each job, with the message in ``metadata["error"]``; the next call
    tries again.  Records already ``DONE`` with stored counts of their
    own job ids are skipped unless ``refetch``; counts left by a replaced job
    are fetched over.  ``INCOMPLETE`` and ``SUBMITTING`` records are not fetched.
    Supplied ``jobs`` handles whose job ids do not match the current manifest are
    ignored so a stale handle cannot overwrite a replacement's status or counts;
    the manifest is also re-checked under the run-directory lock before saving.
    If another session has changed a record since it was read, that change is kept
    and only counts that are still missing are saved.
    Returns the executions fetched by this call.
    """

    run = _as_run(run)
    jobs = dict(jobs or {})
    with lock_run_dir(run.path):
        run.reload()
        pending = _pending_records(run, jobs, refetch)
    if not pending:
        return {}
    bundle = bundle or rebuild_bundle(run)
    outcomes: list[tuple[JobRecord, JobRecord, CircuitExecution | None, Any]] = []
    for record in pending:
        if record.basis in jobs and not _handle_matches_record(jobs[record.basis], record):
            continue
        answer = replace(record, metadata=_without_error(record.metadata))
        try:
            if record.basis in jobs:
                status, execution, usage = _in_memory_result(run, answer, jobs[record.basis])
            else:
                executor = _retriever(run, executor)
                status, execution, usage = _retrieved_result(run, answer, executor, bundle)
        except Exception as exc:  # noqa: BLE001 - keep other bases fetchable
            status, execution, usage = record.status, None, None
            answer.metadata["error"] = _error_text(exc)
        outcomes.append((record, replace(answer, status=status), execution, usage))
    fetched: dict[str, CircuitExecution] = {}
    if not outcomes:
        return fetched
    with lock_run_dir(run.path):
        run.reload()
        updated = {record.basis: record for record in run.manifest.jobs}
        for asked, answer, execution, usage in outcomes:
            basis = asked.basis
            current = updated.get(basis)
            if current is None or current.job_ids != asked.job_ids:
                continue
            if execution is not None:
                fetched[basis] = execution
            if current != asked and (execution is None or _is_collected(run, current)):
                continue  # another session saved a newer record; only missing counts are added
            if execution is None:
                updated[basis] = answer
                continue
            merged = {**current.metadata, **answer.metadata}
            if len(current.job_ids) > 1:
                merged["job_statuses"] = [DONE] * len(current.job_ids)
            updated[basis] = _stored_record(
                run, replace(current, metadata=merged), execution, usage
            )
        run.manifest = replace(
            run.manifest, jobs=tuple(updated[record.basis] for record in run.manifest.jobs)
        )
        run.save()
    return fetched


def refresh_status(run: Run | str | Path, *, executor: Any = None) -> dict[str, str]:
    """Ask the provider for the status of every unfinished job; update the manifest.

    Local runs keep their recorded status (their jobs lived in the submitting
    session).  For multi-job (IonQ) bases, each accepted job is queried
    individually and stored in ``metadata["job_statuses"]``.  Query errors, and
    an executor whose ``provider`` is not the run's, keep the last known status of
    the job and store the message in ``metadata["error"]``.  If another session has
    changed a record since it was read, that change is kept.  Returns
    ``{basis: status}``.
    """

    run = _as_run(run)
    with lock_run_dir(run.path):
        run.reload()
        snapshot = list(run.manifest.jobs)
        is_local = run.manifest.local_backend
    changes: list[tuple[JobRecord, JobRecord]] = []
    for record in snapshot:
        if record.status in (DONE, SUBMITTING) or is_local:
            continue
        if record.status == INCOMPLETE and not any(record.job_ids):
            continue
        answer = replace(record, metadata=_without_error(record.metadata))
        status = record.status
        try:
            executor = _retriever(run, executor)
            _, statuses = look_up_jobs(executor, answer)
        except Exception as exc:  # noqa: BLE001 - report, keep the other bases
            answer.metadata["error"] = _error_text(exc)
        else:
            missing = len(statuses) > 1 and not all(job_id for job_id, _ in record.slots())
            if missing or status == INCOMPLETE:
                status = INCOMPLETE  # until its missing jobs are submitted
            else:
                status = combine_job_statuses(statuses)
        changes.append((record, replace(answer, status=status)))
    if changes:
        with lock_run_dir(run.path):
            run.reload()
            updated = {record.basis: record for record in run.manifest.jobs}
            for asked, answer in changes:
                if updated.get(asked.basis) == asked:  # else another session saved a newer record
                    updated[asked.basis] = answer
            run.manifest = replace(
                run.manifest, jobs=tuple(updated[record.basis] for record in run.manifest.jobs)
            )
            run.save()
    return {record.basis: record.status for record in run.manifest.jobs}
