"""Run lifecycle: creation, circuit storage, submission, status refresh and fetching."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import replace
from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any
import uuid

from qiskit import QuantumCircuit, qpy

from ..circuits import CircuitBundle, add_final_measurements
from ..execution import CircuitExecution
from ..executors.base import _FINAL_FAILURE_STATES, ExecutionJob, check_basis
from ..workflows import bundle_description, circuit_resources, environment_report, lattice_label
from ._json import _clean, _safe_name, _utc_now, _write_json
from .manifest import (
    DONE,
    INCOMPLETE,
    MANIFEST_NAME,
    RETRIEVE_FAILED,
    JobRecord,
    Run,
    RunManifest,
    _as_run,
    _protocol_dict,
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
def _plan_circuits(plan: Any) -> tuple[list[QuantumCircuit], list[QuantumCircuit]]:
    instances = getattr(plan, "instances", None)
    if instances is not None:  # IonQPlan: one CompiledPlan per input instance
        return (
            [item.measured_circuit for item in instances],
            [item.transpiled_circuit for item in instances],
        )
    return [plan.measured_circuit], [plan.transpiled_circuit]


def _save_circuits(path: Path, circuits: Sequence[QuantumCircuit]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as handle:
        qpy.dump(list(circuits), handle)
    header = f"# {len(circuits)} circuit(s); drawing of circuit 0\n"
    drawing = str(circuits[0].draw(output="text", fold=160))
    path.with_suffix(".txt").write_text(header + drawing + "\n", encoding="utf-8")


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
        measured, transpiled = _plan_circuits(plan)
        stats = plan.to_dict()
    else:
        measured, transpiled = [add_final_measurements(bundle, basis)], []
        stats = circuit_resources(measured[0], "measured")
    _save_circuits(path / "circuits" / f"{basis}_measured.qpy", measured)
    if transpiled:
        _save_circuits(path / "circuits" / f"{basis}_transpiled.qpy", transpiled)
    calibration_circuits = getattr(plan, "calibration_circuits", ())
    if calibration_circuits:
        _save_circuits(path / "circuits" / f"{basis}_readout_calibration.qpy", calibration_circuits)
    return stats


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
def _job_status(job: ExecutionJob) -> str:
    try:
        return job.status()
    except Exception:  # noqa: BLE001 - status needs the network for remote jobs
        return "SUBMITTED"


def record_jobs(
    run: Run,
    jobs: Mapping[str, ExecutionJob],
    *,
    submitted_utc: str | None = None,
    status: str | None = None,
) -> Run:
    """Store job ids, status, shots and re-fetch metadata of submitted jobs.

    ``status`` overrides the status the jobs report (:func:`submit_run` records
    ``"INCOMPLETE"`` while a basis is still being submitted).  When a basis
    already had other jobs, their ids stay in ``metadata["replaced_job_ids"]``.
    """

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
        if previous is not None:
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
            status=status or _job_status(job),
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


def _needs_submission(run: Run, basis: str, resubmit: set[str]) -> bool:
    """Whether :func:`submit_run` submits ``basis``; refuses a part-submitted one."""

    record = run.manifest.job(basis)
    if record is None or basis in resubmit or run.manifest.local_backend:
        return True
    if record.status == INCOMPLETE:
        raise ValueError(
            f"Basis {basis!r} of run {run.run_id!r} was only partly submitted: the provider "
            f"accepted job(s) {', '.join(record.job_ids)} before the submission stopped. "
            "Submitting it again would pay for them twice. Cancel them with the provider "
            f"if needed, then pass resubmit=[{basis!r}] to submit the whole basis again."
        )
    return record.status in _FINAL_FAILURE_STATES


def _submit_basis(run: Run, executor: Any, bundle: CircuitBundle, basis: str) -> ExecutionJob:
    """Submit one basis; jobs accepted while it is still incomplete are saved at once."""

    plan = run.plans.get(basis)
    submit_for_run = getattr(executor, "submit_for_run", None)
    if callable(submit_for_run):

        def save_accepted(job: ExecutionJob) -> None:
            record_jobs(run, {basis: job}, status=INCOMPLETE)

        return submit_for_run(bundle, basis, plan, on_job=save_accepted)
    submit_plan = getattr(executor, "submit_plan", None)
    if plan is not None and callable(submit_plan) and getattr(plan, "instances", None) is None:
        return submit_plan(bundle, plan)
    return executor.submit(bundle, basis)


def submit_run(
    run: Run,
    executor: Any,
    bundle: CircuitBundle,
    *,
    resubmit: Sequence[str] = (),
) -> dict[str, ExecutionJob]:
    """Submit the bases of ``run`` that need a job; save each job once it is accepted.

    The manifest is written after every accepted job, before the next one is
    submitted (IonQ: after every provider job of a basis, recorded as
    ``"INCOMPLETE"`` until the basis is complete), so a failure part-way keeps
    the ids of the jobs already accepted.

    On a remote backend, a basis whose job is alive or done is not submitted
    again, so calling this again after a failure submits only what is
    missing; a basis whose job failed (``ERROR``, ``CANCELLED``, ``FAILED``) is submitted
    again; an ``"INCOMPLETE"`` basis is refused, since resubmitting it would
    pay for its accepted jobs twice.  ``resubmit`` names bases to submit again
    regardless; their earlier job ids stay in ``metadata["replaced_job_ids"]``.
    Local runs submit every basis: their results live only in this session.

    IBM plans recorded by :func:`create_run` in this session are submitted
    as compiled (``submit_plan``); other executors resubmit from the bundle
    (IonQ recompiles for the real backend with the same seeded instances).
    The executor's submission lock applies.  Returns the jobs this call submitted.
    """

    again = {check_basis(basis) for basis in resubmit}
    unknown = sorted(again - set(run.manifest.bases))
    if unknown:
        raise ValueError(f"resubmit names bases that run {run.run_id!r} does not have: {unknown}")
    todo = [basis for basis in run.manifest.bases if _needs_submission(run, basis, again)]
    jobs: dict[str, ExecutionJob] = {}
    for basis in todo:
        jobs[basis] = _submit_basis(run, executor, bundle, basis)
        record_jobs(run, {basis: jobs[basis]})
    return jobs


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


def _with_error(metadata: Mapping[str, Any], exc: Exception) -> dict[str, Any]:
    return {**metadata, "error": f"{type(exc).__name__}: {exc}"}


def _without_error(metadata: Mapping[str, Any]) -> dict[str, Any]:
    return {key: value for key, value in metadata.items() if key != "error"}


def _pending_records(
    run: Run, jobs: Mapping[str, ExecutionJob], refetch: bool
) -> list[JobRecord]:
    """Records still to fetch; a local run must have their jobs in ``jobs``.

    A record is pending unless it is ``DONE`` with counts of its own job ids
    stored; ``INCOMPLETE`` records (part-submitted bases) are never fetched.
    """

    pending = [
        record
        for record in run.manifest.jobs
        if record.status != INCOMPLETE
        and (refetch or record.status != DONE or not run.has_counts(record.basis))
    ]
    missing_local = [record.basis for record in pending if record.basis not in jobs]
    if run.manifest.local_backend and missing_local:
        raise ValueError(
            f"Run {run.run_id!r} used a local backend; its results exist only in the "
            f"submitting session. Pass jobs= (from submit_run) for bases {missing_local}."
        )
    return pending


def _in_memory_result(run: Run, handle: ExecutionJob):
    """(status, execution or None, usage seconds) of a job from this session."""

    status = _job_status(handle)
    if status != DONE and not run.manifest.local_backend:
        return status, None, None
    execution = handle.result()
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
        usage_seconds=None if usage is None else float(usage),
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
    is refused, as a retrieval error.  Unfinished jobs keep their reported
    status; retrieval errors set ``RETRIEVE_FAILED`` with the message in
    ``metadata["error"]``.  Records already ``DONE`` with stored counts of their
    own job ids are skipped unless ``refetch``; counts left by a replaced job
    are fetched over.  ``INCOMPLETE`` records are not fetched.  Returns the
    executions fetched by this call.
    """

    run = _as_run(run)
    jobs = dict(jobs or {})
    pending = _pending_records(run, jobs, refetch)
    if not pending:
        return {}
    bundle = bundle or rebuild_bundle(run)
    fetched: dict[str, CircuitExecution] = {}
    updated = {record.basis: record for record in run.manifest.jobs}
    for record in pending:
        try:
            if record.basis in jobs:
                status, execution, usage = _in_memory_result(run, jobs[record.basis])
            else:
                executor = _retriever(run, executor)
                status, execution, usage = _retrieved_result(run, record, executor, bundle)
        except Exception as exc:  # noqa: BLE001 - keep other bases fetchable
            updated[record.basis] = replace(
                record, status=RETRIEVE_FAILED, metadata=_with_error(record.metadata, exc)
            )
            continue
        if execution is None:
            updated[record.basis] = replace(record, status=status)
            continue
        updated[record.basis] = _stored_record(run, record, execution, usage)
        fetched[record.basis] = execution
    run.manifest = replace(
        run.manifest, jobs=tuple(updated[record.basis] for record in run.manifest.jobs)
    )
    run.save()
    return fetched


def refresh_status(run: Run | str | Path, *, executor: Any = None) -> dict[str, str]:
    """Ask the provider for the status of every unfinished job; update the manifest.

    Local runs keep their recorded status (their jobs lived in the submitting
    session).  Query errors, and an executor whose ``provider`` is not the
    run's, keep the old status and store the message in ``metadata["error"]``.
    Returns ``{basis: status}``.
    """

    run = _as_run(run)
    updated = []
    for record in run.manifest.jobs:
        if record.status in (DONE, INCOMPLETE) or run.manifest.local_backend:
            updated.append(record)
            continue
        try:
            executor = _retriever(run, executor)
            raw_jobs = [executor.retrieve_job(job_id) for job_id in record.job_ids]
            status = ExecutionJob(
                provider=run.manifest.provider,
                backend=run.manifest.backend,
                raw_jobs=raw_jobs,
                loader=lambda raw: raw,
            ).status()
            updated.append(replace(record, status=status, metadata=_without_error(record.metadata)))
        except Exception as exc:  # noqa: BLE001 - report, keep the other bases
            updated.append(replace(record, metadata=_with_error(record.metadata, exc)))
    run.manifest = replace(run.manifest, jobs=tuple(updated))
    run.save()
    return {record.basis: record.status for record in run.manifest.jobs}
