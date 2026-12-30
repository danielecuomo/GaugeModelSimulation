"""Command-line entry point for common Gauge ITE tasks."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from .config import ExecutionConfig, ExperimentConfig, OBSERVABLES, thaw
from .circuits import build_tfim_circuit
from .execution import decode_counts
from .executors import create_executor
from .experiments import ExperimentResult, GaugeITEExperiment
from .models import TFIMSpec
from .protocols import ANGLE_MAPPINGS, ARCHITECTURES, INPUT_MODES, ITEProtocol
from .workflows import (
    inspect_architectures,
    lattice_label,
    quickstart_report,
)


def _comma_values(value: str, cast=float) -> tuple:
    try:
        return tuple(cast(part.strip()) for part in value.split(",") if part.strip())
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def _sign_values(value: str) -> tuple[int, ...]:
    signs = _comma_values(value, int)
    if any(sign not in (-1, 1) for sign in signs):
        raise argparse.ArgumentTypeError("signs must contain only +1 and -1")
    return signs


def _bit_values(value: str) -> tuple[int, ...]:
    compact = value.replace(",", "").replace(" ", "")
    if not compact or set(compact) - {"0", "1"}:
        raise argparse.ArgumentTypeError("basis bits must contain only 0 and 1")
    return tuple(int(bit) for bit in compact)


def _provider_option(value: str) -> tuple[str, object]:
    """Parse ``KEY=VALUE``; VALUE is JSON when it parses, otherwise a string."""

    key, separator, raw = value.partition("=")
    key = key.strip()
    if not separator or not key:
        raise argparse.ArgumentTypeError(
            f"provider options must look like KEY=VALUE, got {value!r}"
        )
    try:
        parsed: object = json.loads(raw)
    except json.JSONDecodeError:
        parsed = raw
    return key, parsed


def _add_model_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--rows", type=int, default=2)
    parser.add_argument("--cols", type=int, default=2)
    parser.add_argument("--boundary", choices=("open", "periodic"), default="open")
    parser.add_argument("--gamma", type=float, default=float(np.pi / 4))
    parser.add_argument("--eta", type=float, default=float(np.pi / 4))
    parser.add_argument(
        "--compiled-bond-signs",
        type=_sign_values,
        help="Comma-separated fixed bond signs, for example 1,-1,1,1.",
    )


def _add_protocol_arguments(
    parser: argparse.ArgumentParser,
    *,
    include_architecture: bool = True,
) -> None:
    parser.add_argument("--beta", type=float, default=0.75)
    parser.add_argument("--steps", type=int, default=1)
    if include_architecture:
        parser.add_argument(
            "--architecture",
            choices=tuple(sorted(ARCHITECTURES)),
            default="coherent_reuse",
        )
    parser.add_argument(
        "--angle-mapping",
        choices=tuple(sorted(ANGLE_MAPPINGS)),
        default="exact_kraus",
    )
    parser.add_argument(
        "--input-mode",
        choices=tuple(sorted(INPUT_MODES)),
        default="purification",
    )
    parser.add_argument("--basis-bits", type=_bit_values)


def _spec_from_args(args) -> TFIMSpec:
    return TFIMSpec.rectangular(
        rows=args.rows,
        cols=args.cols,
        gamma=args.gamma,
        eta=args.eta,
        compiled_bond_signs=args.compiled_bond_signs,
        boundary=args.boundary,
    )


def _protocol_from_args(args) -> ITEProtocol:
    return ITEProtocol(
        beta=args.beta,
        steps=args.steps,
        architecture=args.architecture,
        angle_mapping=args.angle_mapping,
        input_mode=args.input_mode,
        basis_bits=args.basis_bits,
    )


def _command_quickstart(args) -> int:
    spec = _spec_from_args(args)
    protocol = _protocol_from_args(args)
    beta_values = args.beta_values or (0.0, 0.25, 0.5, args.beta)
    report = quickstart_report(spec, protocol, beta_values)
    print(f"Exact clean ground-state energy: {report['ground_energy']:.8f}")
    if "circuit_energy" in report:
        print(f"Circuit energy at beta={args.beta:g}: {report['circuit_energy']:.8f}")
        print(f"Class reconstruction error: {report['energy_closure_error']:.3e}")
    print("\nExact clean thermodynamics")
    print(report["clean_thermodynamics"].round(8).to_string(index=False))
    print("\nCircuit gauge-class probabilities")
    print(report["class_probabilities"].round(8).to_string(index=False))
    if args.output:
        output = Path(args.output)
        output.mkdir(parents=True, exist_ok=True)
        report["clean_thermodynamics"].to_csv(output / "clean_thermodynamics.csv", index=False)
        report["class_probabilities"].to_csv(output / "class_probabilities.csv", index=False)
        report["resources"].to_csv(output / "resources.csv", index=False)
        print(f"\nSaved tables to {output.resolve()}")
    return 0


def _dry_run(args, spec: TFIMSpec, protocol: ITEProtocol, config: ExecutionConfig) -> int:
    """Compile only and print the plan as JSON; nothing is submitted."""

    executor = create_executor(config)
    compile_plan = getattr(executor, "compile", None)
    if compile_plan is None:
        raise ValueError(
            f"--dry-run is available for --provider ibm or ionq, not {config.provider!r}."
        )
    bundle = build_tfim_circuit(spec, protocol)
    bases = ("z", "x") if args.observable == "energy" else (args.basis,)
    report = {
        "dry_run": True,
        "submitted": False,
        "provider": config.provider,
        "backend": config.backend if isinstance(config.backend, str) else repr(config.backend),
        "shots": config.shots,
        "seed": config.seed,
        "optimization_level": config.resolved_optimization_level,
        "provider_options": {key: thaw(value) for key, value in config.provider_options},
        "observable": args.observable,
        "lattice": lattice_label(spec.lattice),
        "protocol": asdict(protocol),
        "plans": {basis: compile_plan(bundle, basis).to_dict() for basis in bases},
    }
    if getattr(args, "format", "json") == "text":
        from .display import format_dry_run_report

        print(format_dry_run_report(report))
    else:
        print(json.dumps(report, indent=2, sort_keys=True, default=str))
    return 0


def _command_run(args) -> int:
    spec = _spec_from_args(args)
    protocol = _protocol_from_args(args)
    execution_config = ExecutionConfig(
        provider=args.provider,
        backend=args.backend,
        shots=args.shots,
        seed=args.seed,
        optimization_level=args.optimization_level,
        profile=args.profile,
        instance=args.instance,
        submit=args.submit and not args.dry_run,
        provider_options=tuple(args.provider_option or ()),
    )
    if args.dry_run:
        return _dry_run(args, spec, protocol, execution_config)
    experiment = GaugeITEExperiment(spec, protocol, execution=execution_config)
    if args.observable == "energy":
        result = experiment.run("energy")
    elif args.basis == "ancilla":
        result = experiment.run(args.observable)
    else:
        raw_execution = experiment.execute(args.basis)
        decoded = decode_counts(experiment.bundle, raw_execution.counts)
        result = ExperimentResult(
            config=ExperimentConfig(
                spec=spec,
                protocol=protocol,
                observable=args.observable,
                execution=execution_config,
            ),
            bundle=experiment.bundle,
            executions={args.basis: raw_execution},
            analysis={**decoded, "interpretation": protocol.interpretation},
            warnings=experiment.interpretation_notes(args.observable),
        )

    if args.save:
        artifacts = result.save(
            output_root=args.output_root,
            run_name=args.run_name,
            save_mpl=not args.no_png,
        )
        output_dir = artifacts.output_dir if hasattr(artifacts, "output_dir") else artifacts["output_dir"]
        print(f"Saved complete run to {output_dir.resolve()}")
    else:
        print("Run completed in memory; no output files were written.")
        print("Add --save if you want circuits, counts, and tables on disk.")

    for basis, execution in result.executions.items():
        print(
            f"{basis.upper()} run: provider={execution.provider}, "
            f"backend={execution.backend_name}, job_id={execution.job_id or 'local'}"
        )
    for note in result.warnings:
        print(f"Interpretation: {note}")
    if args.observable == "energy":
        summary = {
            key: result.analysis[key]
            for key in (
                "direct_unconditioned_energy",
                "class_reconstructed_energy",
                "absolute_closure_error",
            )
        }
        classes = result.analysis["class_energies"]
        print(json.dumps(summary, indent=2))
        print("\nClass-conditioned energy table")
    else:
        summary = result.analysis["summary"]
        classes = result.analysis["classes"]
        print(json.dumps(summary, indent=2))
        print("\nGauge-class table")
    print(classes.round(8).to_string(index=False))
    return 0


def _command_configure_ibm(args) -> int:
    from .accounts import configure_ibm_account

    result = configure_ibm_account(
        profile=args.profile,
        instance=args.instance,
        channel=args.channel,
        overwrite=args.overwrite,
        set_as_default=not args.no_default,
    )
    print(json.dumps(result, indent=2))
    print("The token was saved by Qiskit Runtime and was not written to this repository.")
    return 0


def _command_account_check(args) -> int:
    from .accounts import ibm_account_status

    result = ibm_account_status(profile=args.profile)
    print(json.dumps(result, indent=2))
    return 0 if result["configured"] else 1


def _command_draw(args) -> int:
    table = inspect_architectures(
        _spec_from_args(args),
        beta=args.beta,
        steps=args.steps,
        angle_mapping=args.angle_mapping,
        input_mode=args.input_mode,
        basis_bits=args.basis_bits,
        output_dir=args.output,
        optimization_level=args.optimization_level,
        save_mpl=not args.no_png,
    )
    print(table.to_string(index=False))
    print(f"\nSaved circuit files to {Path(args.output).resolve()}")
    print(
        "Persistent records are selected from fresh or measure-reset data; "
        "they are not a separate circuit architecture."
    )
    return 0


def _command_classify(args) -> int:
    counts = json.loads(Path(args.counts).read_text(encoding="utf-8"))
    bundle = build_tfim_circuit(_spec_from_args(args), _protocol_from_args(args))
    result = decode_counts(bundle, counts)
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    result["branches"].to_csv(output / "branches.csv", index=False)
    result["classes"].to_csv(output / "classes.csv", index=False)
    (output / "summary.json").write_text(
        json.dumps(result["summary"], indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(result["classes"].round(8).to_string(index=False))
    print(f"\nSaved decoded tables to {output.resolve()}")
    return 0


def _qubit_values(value: str) -> tuple[int, ...]:
    try:
        return tuple(int(item) for item in value.split(",") if item.strip())
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"expected comma-separated qubits, got {value!r}") from exc


def _basis_names(value: str) -> tuple[str, ...]:
    names = tuple(dict.fromkeys(item.strip().lower() for item in value.split(",") if item.strip()))
    if not names or set(names) - {"ancilla", "z", "x"}:
        raise argparse.ArgumentTypeError(f"bases must be drawn from ancilla,z,x; got {value!r}")
    return names


def _print_json(value: object) -> None:
    print(json.dumps(value, indent=2, sort_keys=True, default=str))


def _qpu_seconds(plans) -> float | None:
    """Rough QPU time of all plans (experiments and same-job readout calibrations)."""

    from .executors.ibm import plan_qpu_seconds

    total = 0.0
    for plan in plans:
        seconds = plan_qpu_seconds(plan.metadata)
        if seconds is None:
            return None
        total += seconds
    return round(total, 3)


def _validate_heavy_hex_args(args) -> None:
    if args.server_dry_run and args.submit:
        raise ValueError("Choose --server-dry-run (no QPU time) or --submit, not both.")
    if not args.server_dry_run_timeout >= 0:
        raise ValueError("--server-dry-run-timeout must be zero or a positive number of seconds.")


def _heavy_hex_report(
    args, embedding, bundle, plans, predictions, faulty_qubits, faulty_couplers
) -> dict[str, object]:
    return {
        "dry_run": not args.submit,
        "submitted": False,
        "backend": plans[args.bases[0]].backend_name,
        "shots": args.shots,
        "seed_transpiler": args.seed,
        "optimization_level": args.optimization_level,
        "beta": args.beta,
        "input": args.input,
        "basis_bits": None if args.basis_bits is None else list(args.basis_bits),
        "gate_order": args.gate_order,
        "readout_calibration": args.readout_calibration,
        "qpu_time_estimate_seconds": _qpu_seconds(plans.values()),
        "dynamic": any(plan.dynamic for plan in plans.values()),
        "embedding": {
            **embedding.summary(),
            "spin_qubits": list(embedding.spin_qubits),
            "bond_ancillas": list(embedding.bond_ancillas),
            "field_qubits": list(embedding.field_qubits),
            "physical_layout": list(bundle.physical_layout),
            "calibration_aware": not args.no_calibration,
            "excluded": list(args.exclude),
            "avoided_faulty": {
                "qubits": sorted(faulty_qubits),
                "couplers": [list(pair) for pair in sorted(faulty_couplers)],
            },
        },
        "plans": {basis: plan.to_dict() for basis, plan in plans.items()},
        "predictions": predictions,
    }


def _run_server_dry_runs(args, executor, bundle, plans, report: dict[str, object]) -> bool:
    checks = {
        basis: executor.server_dry_run(bundle, plan, timeout=args.server_dry_run_timeout)
        for basis, plan in plans.items()
    }
    estimates = [check["quantum_seconds_estimate"] for check in checks.values()]
    report["server_dry_run"] = checks
    report["server_quantum_seconds_estimate"] = (
        None if any(value is None for value in estimates) else round(sum(estimates), 3)
    )
    return any("error" in check for check in checks.values())


def _save_or_submit_heavy_hex(
    args, executor, bundle, plans, predictions, report: dict[str, object]
) -> None:
    from .runs import Run

    run = Run.create(
        bundle,
        executor,
        bases=args.bases,
        root=args.output_root,
        run_id=args.run_name,
        plans=plans,
        predictions=predictions,
    )
    report["run_dir"] = str(run.path)
    if args.submit:
        _submit_and_report(run, executor, bundle, report)


def _submit_and_report(run, executor, bundle, report: dict[str, object], **options) -> None:
    """Submit ``run``; a local run lives only in this session, so it is analysed at once."""

    jobs = run.submit(executor, bundle, **options)
    report["submitted"] = bool(jobs)
    report["jobs"] = {basis: list(job.job_ids) for basis, job in jobs.items()}
    if run.manifest.local_backend:
        run.fetch(jobs=jobs, bundle=bundle)
        report["analysis"] = run.analyse(bundle=bundle)["summary"]
    else:
        report["next_step"] = f"gauge-ite jobs fetch {run.path}"


def _command_heavy_hex(args) -> int:
    """Embed, build and compile a heavy-hex patch; save or submit only on request."""

    from .executors.ibm import IBMRuntimeExecutor, is_local_backend
    from .heavy_hex import faulty_components
    from .workflows import heavy_hex_bundle, heavy_hex_patch, planted_predictions

    _validate_heavy_hex_args(args)
    executor = IBMRuntimeExecutor(
        backend=args.backend,
        shots=args.shots,
        profile=args.profile,
        instance=args.instance,
        optimization_level=args.optimization_level,
        submit=args.submit,
        seed_transpiler=args.seed,
        readout_calibration=args.readout_calibration,
    )
    backend = executor.resolve_backend()  # device names need the saved profile
    if args.server_dry_run and is_local_backend(backend):
        raise ValueError(
            f"--server-dry-run needs an IBM device backend; {args.backend!r} runs locally, "
            "where Runtime ignores dry_run. Name the device (e.g. ibm_fez) with --profile."
        )
    faulty_qubits, faulty_couplers = faulty_components(backend)
    embedding, spec = heavy_hex_patch(
        backend,
        args.spins,
        calibration=not args.no_calibration,
        exclude=args.exclude,
        gamma=args.gamma,
        eta=args.eta,
    )
    bundle = heavy_hex_bundle(
        embedding, spec, args.beta, args.input, args.basis_bits, gate_order=args.gate_order
    )
    predictions = planted_predictions(spec, args.beta)
    plans = {basis: executor.compile(bundle, basis) for basis in args.bases}
    report = _heavy_hex_report(
        args, embedding, bundle, plans, predictions, faulty_qubits, faulty_couplers
    )
    server_failed = (
        _run_server_dry_runs(args, executor, bundle, plans, report)
        if args.server_dry_run
        else False
    )
    if args.save or args.submit:
        _save_or_submit_heavy_hex(args, executor, bundle, plans, predictions, report)
    if getattr(args, "format", "json") == "text":
        from .display import format_heavy_hex_report

        print(format_heavy_hex_report(report))
    else:
        _print_json(report)
    return 1 if server_failed else 0  # a failed server check exits 1 after the full report


_LOCAL_RUN_MESSAGE = (
    "Run {run_id!r} used a local backend ({backend}); its jobs lived in the Python session "
    "that submitted them, so their results must be fetched in that session "
    "(run.fetch(jobs=...)). Re-run it to get new results."
)


def _job_rows(run) -> dict[str, object]:
    return {
        record.basis: {
            "job_ids": list(record.job_ids),
            "status": record.status,
            "counts": record.counts_path,
            **({"error": record.metadata["error"]} if "error" in record.metadata else {}),
        }
        for record in run.manifest.jobs
    }


def _print_jobs_output(report: dict[str, object], args) -> None:
    if getattr(args, "format", "json") == "text":
        from .display import format_jobs_report

        print(format_jobs_report(report, args.jobs_command))
    else:
        _print_json(report)


def _command_submit(args) -> int:
    """Submit the bases of a saved run that still need a job, or list them."""

    from .runs import Run, bases_to_submit, executor_for_run, run_preflight, stats_to_submit

    run = Run.load(args.run_dir)
    manifest = run.manifest
    # The preview needs it too: it refuses what --submit would refuse.
    executor = executor_for_run(manifest, profile=args.profile, instance=args.instance, submit=True)
    options = {"resubmit": args.resubmit, "rerun": args.rerun}
    if manifest.local_backend and not args.rerun:  # do not simulate the stored counts again
        options["rerun"] = [basis for basis in manifest.bases if not run.has_counts(basis)]
    finished = manifest.local_backend and not options["rerun"]
    checked = None if args.submit else executor  # submit_run checks the settings itself
    needed = {} if finished else bases_to_submit(run, **options, executor=checked)
    stats = stats_to_submit(run, needed, rerun=options["rerun"])
    report: dict[str, object] = {
        "run_id": run.run_id,
        "provider": manifest.provider,
        "backend": manifest.backend,
        "local_backend": manifest.local_backend,
        "to_submit": {
            "bases": list(needed),
            "shots": {basis: row["shots"] for basis, row in stats.items()},
            **run_preflight(stats),
        },
        "submitted": False,
    }
    if needed and args.submit:
        _submit_and_report(run, executor, run.rebuild_bundle(), report, **options)
    elif needed:
        report["next_step"] = "Nothing was sent. Add --submit to send these jobs."
    report["jobs"] = _job_rows(run)
    _print_jobs_output(report, args)
    # Remote jobs have no counts yet; a simulation without them has failed.
    failed = args.submit and manifest.local_backend and not all(map(run.has_counts, needed))
    return 1 if failed else 0


def _command_list(args) -> int:
    """The saved runs of a folder, newest first."""

    from .runs import MANIFEST_NAME, Run

    if not args.root.is_dir():
        raise FileNotFoundError(f"{args.root} is not a folder.")
    rows = []
    for path in args.root.glob(f"*/{MANIFEST_NAME}"):
        file, counts = path, []
        try:
            run = Run.load(path)
            for basis in run.manifest.bases:
                file = run.counts_path(basis)
                if run.has_counts(basis):
                    counts.append(basis)
        except Exception as exc:  # whatever is wrong with one run, the others are listed
            reason = f"{file.relative_to(path.parent)}: {type(exc).__name__}: {exc}"
            rows.append({"run_id": path.parent.name, "error": reason})
            continue
        manifest = run.manifest
        records = {record.basis: record.status for record in manifest.jobs}
        rows.append(
            {
                "run_id": run.run_id,
                "created_utc": manifest.created_utc,
                "backend": manifest.backend,
                "beta": manifest.protocol.get("beta"),
                "shots": manifest.shots,
                "jobs": {basis: records.get(basis, "NOT_SUBMITTED") for basis in manifest.bases},
                "counts": counts,
            }
        )
    rows.sort(key=lambda row: str(row.get("created_utc", "")), reverse=True)
    _print_jobs_output({"root": str(args.root), "runs": rows}, args)
    return 0


def _command_jobs(args) -> int:
    """Status, fetch-by-id and analysis of a saved run directory."""

    import sys

    from .runs import Run, executor_for_run

    run = Run.load(args.run_dir)
    if args.jobs_command == "analyse":
        readout = None if args.readout == "none" else args.readout
        _print_jobs_output(run.analyse(readout=readout)["summary"], args)
        return 0
    if not run.manifest.jobs:
        raise ValueError(f"Run {run.run_id!r} has no submitted jobs (it was a dry run).")
    pending = [
        record.basis
        for record in run.manifest.jobs
        if record.status != "DONE" or not run.has_counts(record.basis)
    ]
    report: dict[str, object] = {
        "run_id": run.run_id,
        "provider": run.manifest.provider,
        "backend": run.manifest.backend,
        "local_backend": run.manifest.local_backend,
    }
    if run.manifest.local_backend:
        report["jobs"] = _job_rows(run)
        _print_jobs_output(report, args)
        if pending:
            message = _LOCAL_RUN_MESSAGE.format(run_id=run.run_id, backend=run.manifest.backend)
            print(message, file=sys.stderr)
        return 1 if pending and args.jobs_command == "fetch" else 0
    executor = executor_for_run(run.manifest, profile=args.profile, instance=args.instance)
    if args.jobs_command == "status":
        run.refresh(executor=executor)
    else:
        fetched = run.fetch(executor=executor, refetch=args.refetch)
        report["fetched"] = sorted(fetched)
    report["jobs"] = _job_rows(run)
    _print_jobs_output(report, args)
    return 0


# `gauge-ite paper`: the settings a --config file may change (a command-line flag
# wins over the file, the file over these defaults), and the settings it may only
# restate, because paper.py fixes them.
_PAPER_DEFAULTS: dict[str, Any] = {
    "beta_values": (0.0, 0.25, 0.5, 0.75, 1.0),
    "selected_beta": 0.75,
    "shots": 4096,
    "seed": 2026,
}
_PAPER_FIXED: dict[str, Any] = {
    "operator_lattice": [2, 2],
    "class_lattice": [2, 3],
    "boundary": "open",
    "angle_mapping": "exact_kraus",
    "one_step_architecture": "coherent_reuse",
    "input_mode": "purification",
}
def _beta_list(values: Any) -> tuple[float, ...]:
    if not isinstance(values, list) or not values:
        raise ValueError("expected a non-empty list of numbers")
    return tuple(float(value) for value in values)


_PAPER_CONVERTERS: dict[str, Any] = {
    "beta_values": _beta_list,
    "selected_beta": float,
    "shots": int,
    "seed": int,
}


def _paper_config(path: Path) -> dict[str, Any]:
    """Settings from a ``gauge-ite paper --config`` file; absent keys keep their defaults."""

    config = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(config, dict):
        raise ValueError(f"{path}: a paper config must be a JSON object.")
    unknown = sorted(set(config) - set(_PAPER_DEFAULTS) - set(_PAPER_FIXED))
    if unknown:
        raise ValueError(
            f"{path}: unknown key(s) {', '.join(unknown)}; "
            f"a paper config has {', '.join([*_PAPER_DEFAULTS, *_PAPER_FIXED])}."
        )
    for key, fixed in _PAPER_FIXED.items():
        if key in config and config[key] != fixed:
            raise ValueError(
                f"{path}: {key} must be {json.dumps(fixed)}, because the paper workflow "
                f"fixes it; only {', '.join(_PAPER_DEFAULTS)} can change."
            )
    settings: dict[str, Any] = {}
    for key, convert in _PAPER_CONVERTERS.items():
        if key in config:
            try:
                settings[key] = convert(config[key])
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{path}: invalid {key} {config[key]!r}.") from exc
    return settings


def _command_paper(args) -> int:
    settings = dict(_PAPER_DEFAULTS)
    if args.config is not None:
        settings.update(_paper_config(args.config))
    for key in _PAPER_DEFAULTS:
        if getattr(args, key) is not None:
            settings[key] = getattr(args, key)
    from . import quenched_classes  # paper code loads only for this command

    quenched_classes.reproduce_paper_results(
        args.output,
        beta_values=tuple(settings["beta_values"]),
        selected_beta=float(settings["selected_beta"]),
        shots=int(settings["shots"]),
        seed=int(settings["seed"]),
    )
    print(f"Saved paper tables and figures to {Path(args.output).resolve()}")
    return 0



def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="gauge-ite",
        description="Ancilla-resolved imaginary-time and gauge-class simulation.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    quickstart = subparsers.add_parser(
        "quickstart",
        help="Print ground-state, thermal, circuit-energy, and class information.",
    )
    _add_model_arguments(quickstart)
    _add_protocol_arguments(quickstart)
    quickstart.add_argument("--beta-values", type=lambda value: _comma_values(value, float))
    quickstart.add_argument("--output")
    quickstart.set_defaults(func=_command_quickstart)

    run = subparsers.add_parser(
        "run",
        help="Run on Aer (default), dry-run, or explicitly submit to IBM/IonQ.",
    )
    _add_model_arguments(run)
    _add_protocol_arguments(run)
    run.add_argument("--basis", choices=("ancilla", "z", "x"), default="ancilla")
    run.add_argument(
        "--observable",
        choices=tuple(sorted(OBSERVABLES)),
        default="class_probabilities",
        help="Energy automatically runs both Z and X measurement circuits.",
    )
    run.add_argument("--provider", choices=("aer", "ibm", "ionq", "planted"), default="aer")
    run.add_argument(
        "--backend",
        default="auto",
        help=(
            "Aer uses its default simulator; IBM 'auto' chooses the least busy compatible "
            "device, 'fake_fez'/'fake_torino'/... are offline fake devices, 'emulator:fake_fez' "
            "a local device-like emulator (idle time as late as possible; "
            "'emulator:fake_fez:asap' as soon as possible); IonQ accepts 'simulator' (default) "
            "or 'qpu.<device>'."
        ),
    )
    run.add_argument("--profile", help="Name of a locally saved IBM Runtime profile.")
    run.add_argument("--instance", help="Optional IBM Cloud CRN or service instance.")
    run.add_argument(
        "--provider-option",
        action="append",
        type=_provider_option,
        metavar="KEY=VALUE",
        help=(
            "Provider-specific option, repeatable; VALUE is parsed as JSON when possible. "
            "IBM: initial_layout, sampler_options, require_swap_free, readout_calibration. "
            "IonQ: noise_model, "
            "input_instances, mixed_input, error_mitigation."
        ),
    )
    run.add_argument(
        "--dry-run",
        action="store_true",
        help="Compile only (IBM/IonQ) and print the plan; never submits.",
    )
    run.add_argument(
        "--format",
        choices=("json", "text"),
        default="json",
        help="Output format for --dry-run (default: json; use 'text' for a compact table).",
    )
    run.add_argument(
        "--submit",
        action="store_true",
        help="Required safety confirmation before a real IBM or IonQ job is submitted.",
    )
    run.add_argument("--shots", type=int, default=4096)
    run.add_argument("--seed", type=int, default=2026)
    run.add_argument(
        "--optimization-level",
        type=int,
        choices=range(4),
        help="Defaults to 0 for Aer, 3 for IBM and 1 for IonQ.",
    )
    run.add_argument(
        "--save",
        action="store_true",
        help="Write circuits, counts, tables, and metadata to a run directory.",
    )
    run.add_argument("--output-root", default="runs")
    run.add_argument("--run-name")
    run.add_argument("--no-png", action="store_true")
    run.set_defaults(func=_command_run)

    draw = subparsers.add_parser(
        "draw",
        help="Compare coherent, fresh, and measure-reset circuit architectures.",
    )
    _add_model_arguments(draw)
    _add_protocol_arguments(draw, include_architecture=False)
    draw.add_argument("--optimization-level", type=int, choices=range(4), default=0)
    draw.add_argument("--output", default="artifacts/circuits")
    draw.add_argument("--no-png", action="store_true")
    draw.set_defaults(func=_command_draw)

    classify = subparsers.add_parser(
        "classify",
        help="Decode an existing Qiskit counts JSON file into gauge classes.",
    )
    _add_model_arguments(classify)
    _add_protocol_arguments(classify)
    classify.add_argument("counts")
    classify.add_argument("--output", default="decoded_counts")
    classify.set_defaults(func=_command_classify)

    configure = subparsers.add_parser(
        "configure",
        help="Configure a provider account without placing credentials in code.",
    )
    configure_subparsers = configure.add_subparsers(dest="provider_name", required=True)
    configure_ibm = configure_subparsers.add_parser("ibm")
    configure_ibm.add_argument("--profile", default="default")
    configure_ibm.add_argument("--instance")
    configure_ibm.add_argument("--channel", default="ibm_quantum_platform")
    configure_ibm.add_argument("--overwrite", action="store_true")
    configure_ibm.add_argument("--no-default", action="store_true")
    configure_ibm.set_defaults(func=_command_configure_ibm)

    account = subparsers.add_parser("account", help="Inspect saved provider profiles.")
    account_subparsers = account.add_subparsers(dest="account_command", required=True)
    account_check = account_subparsers.add_parser("check")
    account_check.add_argument("--profile")
    account_check.set_defaults(func=_command_account_check)
    heavy = subparsers.add_parser(
        "heavy-hex",
        help="Plan a SWAP-free honeycomb patch on an IBM heavy-hex device (dry run by default).",
        description=(
            "Embed a honeycomb patch, build the one-step circuit and compile the requested "
            "bases; print the plan and the planted predictions as JSON. Fake backends work "
            "offline; device names need a saved profile even for the dry run. --save writes "
            "a run directory; --submit submits through the executor lock."
        ),
    )
    heavy.add_argument(
        "--backend",
        default="fake_fez",
        help=(
            "fake_fez, fake_torino, ... or ibm_*; emulator:<fake or ibm name> runs a local "
            "device-like emulator (asymmetric readout, idle relaxation scheduled as late as "
            "possible; append ':asap' for as soon as possible) and never submits."
        ),
    )
    heavy.add_argument("--spins", type=int, default=6)
    heavy.add_argument("--beta", type=float, default=1.0)
    heavy.add_argument("--gamma", type=float, default=float(np.pi / 4))
    heavy.add_argument("--eta", type=float, default=float(np.pi / 4))
    heavy.add_argument(
        "--no-calibration",
        action="store_true",
        help=(
            "Ignore readout/two-qubit errors when ranking patches (broken couplers "
            "and faulty qubits are still avoided)."
        ),
    )
    heavy.add_argument("--exclude", type=_qubit_values, default=(), metavar="Q1,Q2")
    heavy.add_argument("--input", choices=("measure_plus", "zero", "basis"), default="measure_plus")
    heavy.add_argument("--basis-bits", type=_bit_values, help="One bit per spin for --input basis.")
    heavy.add_argument(
        "--gate-order",
        choices=("pinned", "compact"),
        default="pinned",
        help=(
            "pinned (default): barriers keep prepared ancillas from waiting under an early or "
            "late schedule; compact: fewest CZ layers, no barriers. Same gates either way."
        ),
    )
    heavy.add_argument(
        "--readout-calibration",
        action="store_true",
        help=(
            "Add an all-|0> and an all-|1> circuit on the measured qubits to every job "
            "(same shots); the analysis then mitigates readout with these same-job errors."
        ),
    )
    heavy.add_argument("--bases", type=_basis_names, default=("ancilla", "z", "x"))
    heavy.add_argument("--shots", type=int, default=4000)
    heavy.add_argument("--seed", type=int, default=2026, help="Transpiler seed.")
    heavy.add_argument("--optimization-level", type=int, choices=range(4), default=1)
    heavy.add_argument("--profile", help="Saved IBM Runtime profile name (device backends).")
    heavy.add_argument("--instance", help="Optional IBM Cloud CRN or service instance.")
    heavy.add_argument("--save", action="store_true", help="Write a run directory.")
    heavy.add_argument("--output-root", default="runs")
    heavy.add_argument("--run-name", help="Run directory name (default: timestamped).")
    heavy.add_argument(
        "--submit",
        action="store_true",
        help="Submit (implies --save). Real devices: only after the explicit go-ahead.",
    )
    heavy.add_argument(
        "--server-dry-run",
        action="store_true",
        help=(
            "Device backends only: send each basis's job to IBM with dry_run=True, so IBM "
            "validates it on the device's mock counterpart and estimates its QPU time; no QPU "
            "time is used and the mock results are not stored. Creates jobs on IBM Quantum. "
            "Exits with status 1 if any basis reports an error."
        ),
    )
    heavy.add_argument(
        "--server-dry-run-timeout",
        type=float,
        default=600.0,
        help="Seconds to wait for each dry-run job (0: do not wait). Default 600.",
    )
    heavy.add_argument(
        "--format",
        choices=("json", "text"),
        default="json",
        help="Output format (default: json; use 'text' for a human-readable summary table).",
    )
    heavy.set_defaults(func=_command_heavy_hex)

    jobs = subparsers.add_parser(
        "jobs", help="Saved runs: list, submit, status, fetch and analysis."
    )
    jobs_subparsers = jobs.add_subparsers(dest="jobs_command", required=True)
    listing = jobs_subparsers.add_parser("list", help="The saved runs of a folder, newest first.")
    listing.add_argument("root", type=Path, nargs="?", default=Path("runs"))
    submit = jobs_subparsers.add_parser(
        "submit", help="Submit the bases of a saved run that still need a job."
    )
    submit.add_argument("run_dir", type=Path)
    submit.add_argument(
        "--submit",
        action="store_true",
        help="Send the jobs (they can cost money). Without it, they are only listed.",
    )
    submit.add_argument(
        "--resubmit",
        type=_basis_names,
        default=(),
        metavar="BASES",
        help="Also repeat jobs that are missing, failed, or may not have arrived (e.g. z,x).",
    )
    submit.add_argument(
        "--rerun",
        type=_basis_names,
        default=(),
        metavar="BASES",
        help="Submit these bases again, even if their jobs are live or done.",
    )
    submit.add_argument("--profile", help="Saved IBM profile (default: the manifest's).")
    submit.add_argument("--instance")
    for command, function in ((listing, _command_list), (submit, _command_submit)):
        command.add_argument("--format", choices=("json", "text"), default="json")
        command.set_defaults(func=function)
    for name, text in (
        ("status", "Query the provider for job status."),
        ("fetch", "Fetch finished jobs by id and store their counts."),
        ("analyse", "Decode stored counts and compare with predictions."),
    ):
        command = jobs_subparsers.add_parser(name, help=text)
        command.add_argument("run_dir", type=Path)
        if name != "analyse":
            command.add_argument("--profile", help="Saved IBM profile (default: the manifest's).")
            command.add_argument("--instance")
        if name == "fetch":
            command.add_argument("--refetch", action="store_true")
        if name == "analyse":
            command.add_argument(
                "--readout",
                choices=("auto", "calibration", "snapshot", "none"),
                default="auto",
                help=(
                    "Readout errors for mitigation: auto (same-job calibration if every job "
                    "has one, else the calibration snapshot), only one of them, or none."
                ),
            )
        command.add_argument(
            "--format",
            choices=("json", "text"),
            default="json",
            help="Output format (default: json; use 'text' for a human-readable summary).",
        )
        command.set_defaults(func=_command_jobs)

    paper = subparsers.add_parser(
        "paper",
        help="Regenerate the Adisa & Cuomo (2026) numerical tables and principal figures.",
    )
    paper.add_argument(
        "--config",
        type=Path,
        help="Optional JSON config (e.g. notebooks/paper_2_quenched_classes/configs/paper_2x3.json).",
    )
    paper.add_argument("--output", default="artifacts/paper")
    paper.add_argument(
        "--beta-values",
        type=lambda value: _comma_values(value, float),
        default=None,
        help="Comma-separated beta values (default: 0.0,0.25,0.5,0.75,1.0).",
    )
    paper.add_argument("--selected-beta", type=float, default=None)
    paper.add_argument("--shots", type=int, default=None)
    paper.add_argument("--seed", type=int, default=None)
    paper.set_defaults(func=_command_paper)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Run the command-line interface."""

    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except (
        ValueError,
        FileNotFoundError,
        FileExistsError,
        ImportError,
        PermissionError,
        RuntimeError,
    ) as exc:
        parser.error(str(exc))
    return 2


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
