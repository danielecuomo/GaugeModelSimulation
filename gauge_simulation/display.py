"""Rich notebook HTML cards and human-readable CLI report formatting.

Uses only the Python standard library so importing this module stays fast and
never pulls in Matplotlib, IPython or hardware provider SDKs. HTML styles use
translucent borders and inherited text colour so cards remain readable in both
light and dark notebook themes.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
import html
from typing import Any


def _esc(value: Any) -> str:
    return html.escape(str(value), quote=True)


def _badge(label: str, tone: str = "neutral") -> str:
    palettes = {
        "ok": ("rgba(34,197,94,0.16)", "rgba(34,197,94,0.45)"),
        "warn": ("rgba(245,158,11,0.18)", "rgba(245,158,11,0.5)"),
        "error": ("rgba(239,68,68,0.18)", "rgba(239,68,68,0.5)"),
        "info": ("rgba(59,130,246,0.16)", "rgba(59,130,246,0.45)"),
        "neutral": ("rgba(128,128,128,0.14)", "rgba(128,128,128,0.35)"),
    }
    bg, border = palettes.get(tone, palettes["neutral"])
    return (
        f'<span style="display:inline-block;padding:1px 7px;border-radius:999px;'
        f"font-size:11px;font-weight:600;background:{bg};border:1px solid {border};"
        f'margin-left:6px;vertical-align:middle;">{_esc(label)}</span>'
    )


def _status_tone(status: str) -> str:
    upper = str(status).upper()
    if upper == "DONE":
        return "ok"
    if upper in ("ERROR", "FAILED", "CANCELLED", "RETRIEVE_FAILED"):
        return "error"
    if upper in ("QUEUED", "RUNNING", "SUBMITTED", "INITIALIZING", "VALIDATING"):
        return "info"
    return "neutral"


def _card(title: str, subtitle: str, badges: Sequence[str], body: str) -> str:
    badge_html = "".join(badges)
    sub_html = (
        f'<div style="font-size:12px;opacity:0.78;margin-top:2px;">{_esc(subtitle)}</div>'
        if subtitle
        else ""
    )
    return (
        '<div style="font-family:ui-sans-serif,system-ui,-apple-system,sans-serif;'
        "border:1px solid rgba(128,128,128,0.32);border-radius:8px;padding:10px 14px;"
        'margin:4px 0;max-width:760px;line-height:1.4;">'
        f'<div style="font-size:14px;font-weight:700;">{_esc(title)}{badge_html}</div>'
        f"{sub_html}"
        f"{body}"
        "</div>"
    )


def _metric_grid(items: Sequence[tuple[str, Any]]) -> str:
    cells = "".join(
        '<div style="padding:5px 8px;border:1px solid rgba(128,128,128,0.22);border-radius:6px;">'
        f'<div style="font-size:11px;opacity:0.72;">{_esc(label)}</div>'
        f'<div style="font-size:13px;font-weight:600;font-family:ui-monospace,monospace;">'
        f"{_esc(value)}</div>"
        "</div>"
        for label, value in items
    )
    return (
        '<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(115px,1fr));'
        f'gap:6px;margin-top:8px;">{cells}</div>'
    )


def _html_table(headers: Sequence[str], rows: Sequence[Sequence[str]]) -> str:
    th = "".join(
        '<th style="text-align:left;padding:4px 8px;border-bottom:1px solid '
        f'rgba(128,128,128,0.32);font-size:12px;">{_esc(h)}</th>'
        for h in headers
    )
    body_rows = []
    for row in rows:
        tds = "".join(
            f'<td style="padding:4px 8px;border-bottom:1px solid rgba(128,128,128,0.16);'
            f'font-size:12px;font-family:ui-monospace,monospace;">{cell}</td>'
            for cell in row
        )
        body_rows.append(f"<tr>{tds}</tr>")
    return (
        '<table style="width:100%;border-collapse:collapse;margin-top:8px;">'
        f"<thead><tr>{th}</tr></thead><tbody>{''.join(body_rows)}</tbody></table>"
    )


def _fmt_float(value: Any, precision: int = 4) -> str:
    if value is None:
        return "—"
    try:
        return f"{float(value):.{precision}f}"
    except (TypeError, ValueError):
        return str(value)


# ------------------------------------------------------- notebook HTML cards
def embedding_html(embedding: Any) -> str:
    """Compact HTML summary card for :class:`HoneycombEmbedding`."""

    backend = embedding.backend_name or "coupling graph"
    reused = sum(bond is not None for bond in embedding.field_reuse_bonds)
    cycle_sizes = ", ".join(str(len(cycle)) for cycle in embedding.cycles) or "none"
    badges = [
        _badge("dynamic" if embedding.is_dynamic else "static", "warn" if embedding.is_dynamic else "ok"),
    ]
    metrics = [
        ("Spins / Bonds", f"{embedding.num_spins} / {embedding.num_bonds}"),
        ("Cycle rank", f"{embedding.cycle_rank} ({cycle_sizes})"),
        ("Qubits", f"{embedding.num_qubits} ({len(embedding.free_field_ancillas)} free, {reused} reused)"),
        ("2q gates", embedding.num_two_qubit_gates),
        ("Error score", _fmt_float(embedding.error_score, 4)),
    ]
    spins_note = (
        '<div style="margin-top:6px;font-size:11px;opacity:0.78;font-family:ui-monospace,monospace;">'
        f"spins: {_esc(list(embedding.spin_qubits))}</div>"
    )
    return _card(
        f"HoneycombEmbedding ({embedding.num_spins} spins)",
        f"backend: {backend} · objective: {embedding.objective}",
        badges,
        _metric_grid(metrics) + spins_note,
    )


def compiled_plan_html(plan: Any) -> str:
    """Compact HTML summary card for :class:`CompiledPlan`."""

    from .executors.ibm import plan_qpu_seconds

    ok = len(plan.problems) == 0
    badges = [
        _badge(plan.basis, "info"),
        _badge("OK" if ok else f"{len(plan.problems)} problem(s)", "ok" if ok else "error"),
    ]
    if plan.dynamic:
        badges.append(_badge("dynamic", "warn"))
    qpu_s = plan_qpu_seconds(plan.metadata) if isinstance(plan.metadata, Mapping) else None
    gate_mix = ", ".join(f"{k}:{v}" for k, v in sorted(plan.two_qubit_gate_counts.items())) or "0"
    metrics = [
        ("Qubits", f"{plan.num_qubits} ({len(plan.physical_qubits)} phys)"),
        ("Depth", plan.depth),
        ("2q gates", f"{plan.two_qubit_gate_count} ({gate_mix})"),
        ("SWAPs", plan.swap_count),
        ("Opt level", plan.optimization_level),
        ("Est. QPU", "—" if qpu_s is None else f"{qpu_s:.3f} s"),
    ]
    extra = ""
    if plan.problems:
        items = "".join(f"<li>{_esc(problem)}</li>" for problem in plan.problems)
        extra = f'<ul style="margin:6px 0 0 18px;font-size:12px;">{items}</ul>'
    return _card(
        f"CompiledPlan ({plan.provider} / {plan.backend_name})",
        f"basis: {plan.basis}",
        badges,
        _metric_grid(metrics) + extra,
    )


def manifest_html(manifest: Any, *, run_path: Any = None) -> str:
    """Compact HTML summary card for :class:`RunManifest` or :class:`Run`."""

    from .runs.batch import run_preflight

    preflight = run_preflight(manifest.compile_stats) if manifest.compile_stats else {}
    badges = [
        _badge("local" if manifest.local_backend else "remote", "neutral" if manifest.local_backend else "info"),
    ]
    if preflight.get("problems"):
        badges.append(_badge("layout problems", "error"))
    qpu_s = preflight.get("qpu_time_estimate_seconds")
    metrics = [
        ("Shots", manifest.shots),
        ("Bases", ", ".join(manifest.bases)),
        ("Input", manifest.input_strategy or "—"),
        ("SWAPs", "—" if preflight.get("swap_count") is None else preflight["swap_count"]),
        ("Est. QPU", "—" if qpu_s is None else f"{qpu_s:.3f} s"),
    ]
    if manifest.jobs:
        rows = []
        for job in manifest.jobs:
            ids = ", ".join(job.job_ids) if job.job_ids else "—"
            usage = "—" if job.usage_seconds is None else f"{job.usage_seconds:.2f} s"
            counts = "yes" if job.counts_path else "no"
            rows.append(
                [
                    _esc(job.basis),
                    _badge(job.status, _status_tone(job.status)),
                    _esc(ids),
                    _esc(counts),
                    _esc(usage),
                ]
            )
        jobs_section = _html_table(["basis", "status", "job_ids", "counts", "usage"], rows)
    else:
        jobs_section = (
            '<div style="margin-top:8px;font-size:12px;opacity:0.75;">'
            "Dry run — no jobs submitted yet.</div>"
        )
    subtitle = f"{manifest.provider} / {manifest.backend}"
    if run_path is not None:
        subtitle += f" · {run_path}"
    title = f"Run: {manifest.run_id}" if run_path is not None else f"RunManifest: {manifest.run_id}"
    return _card(title, subtitle, badges, _metric_grid(metrics) + jobs_section)


def run_html(run: Any) -> str:
    """Compact HTML summary card for :class:`Run`."""

    return manifest_html(run.manifest, run_path=run.path)


def experiment_result_html(result: Any) -> str:
    """Compact HTML summary card for :class:`ExperimentResult`."""

    from .workflows import lattice_label

    spec = result.bundle.spec
    protocol = result.bundle.protocol
    label = lattice_label(spec.lattice)
    backends = ", ".join(sorted(set(result.backend_names.values()))) or "—"
    badges = [_badge(result.config.observable, "info"), _badge(result.bundle.kind, "neutral")]
    metrics: list[tuple[str, Any]] = [
        ("Lattice", f"{label} ({spec.num_system_qubits}q)"),
        ("Beta / Steps", f"{protocol.beta:g} / {protocol.steps}"),
        ("Bases", ", ".join(result.executions)),
        ("Backend", backends),
    ]
    analysis = result.analysis or {}
    if "direct_unconditioned_energy" in analysis:
        metrics.append(("Direct E", _fmt_float(analysis["direct_unconditioned_energy"], 6)))
    if "class_reconstructed_energy" in analysis:
        metrics.append(("Class E", _fmt_float(analysis["class_reconstructed_energy"], 6)))
    if "absolute_closure_error" in analysis:
        metrics.append(("Closure err", f"{float(analysis['absolute_closure_error']):.2e}"))
    extra = ""
    if result.warnings:
        notes = "".join(f"<li>{_esc(note)}</li>" for note in result.warnings)
        extra = f'<ul style="margin:6px 0 0 18px;font-size:12px;opacity:0.82;">{notes}</ul>'
    return _card(
        f"ExperimentResult ({label}, β={protocol.beta:g})",
        f"interpretation: {result.interpretation}",
        badges,
        _metric_grid(metrics) + extra,
    )


# ------------------------------------------------------- CLI text formatters
def _aligned_table(headers: Sequence[str], rows: Sequence[Sequence[Any]]) -> str:
    str_rows = [[str(cell) for cell in row] for row in rows]
    widths = [
        max(len(str(header)), *(len(row[i]) for row in str_rows)) if str_rows else len(str(header))
        for i, header in enumerate(headers)
    ]
    head = "  ".join(str(header).ljust(widths[i]) for i, header in enumerate(headers))
    sep = "  ".join("-" * width for width in widths)
    body = [
        "  ".join(row[i].ljust(widths[i]) for i in range(len(headers))) for row in str_rows
    ]
    return "\n".join([head, sep, *body])


def _dry_run_backend(report: Mapping[str, Any]) -> str:
    """The requested backend, then the one the plans were compiled for if it differs."""

    requested = str(report["backend"])
    compiled = sorted(
        {str(plan["backend"]) for plan in report["plans"].values() if plan.get("backend")}
    )
    if not compiled or compiled == [requested]:
        return requested
    return f"{requested} -> {', '.join(compiled)}"


def format_dry_run_report(report: Mapping[str, Any]) -> str:
    """Human-readable summary of ``gauge-ite run --dry-run``."""

    lines = [
        f"Dry run — {report['provider']} / {_dry_run_backend(report)} "
        f"({report['lattice']}, observable={report['observable']}, shots={report['shots']})",
    ]
    rows = []
    for basis, plan in report["plans"].items():
        if "num_instances" in plan:
            rows.append(
                [
                    basis,
                    plan["num_qubits"],
                    plan.get("two_qubit_gates_per_instance", "—"),
                    plan["num_instances"],
                    plan["num_jobs"],
                    plan.get("input_strategy", "—"),
                ]
            )
        else:
            rows.append(
                [
                    basis,
                    plan["num_qubits"],
                    plan["depth"],
                    plan["two_qubit_gate_count"],
                    plan["swap_count"],
                    "yes" if plan["dynamic"] else "no",
                    "OK" if not plan["problems"] else f"{len(plan['problems'])} problem(s)",
                ]
            )
    first_plan = next(iter(report["plans"].values()), {})
    if "num_instances" in first_plan:
        headers = ["basis", "qubits", "2q/inst", "instances", "jobs", "input"]
    else:
        headers = ["basis", "qubits", "depth", "2q", "swaps", "dynamic", "status"]
    lines.append("")
    lines.append(_aligned_table(headers, rows))
    return "\n".join(lines)


def _heavy_hex_plan_rows(plans: Mapping[str, Mapping[str, Any]]) -> list[list[Any]]:
    from .executors.ibm import plan_qpu_seconds

    rows = []
    for basis, plan in plans.items():
        seconds = plan_qpu_seconds(plan.get("metadata") or {})
        rows.append(
            [
                basis,
                plan["num_qubits"],
                plan["depth"],
                plan["two_qubit_gate_count"],
                plan["swap_count"],
                "yes" if plan["dynamic"] else "no",
                "—" if seconds is None else f"{seconds:.3f}s",
                "OK" if not plan["problems"] else f"{len(plan['problems'])} problem(s)",
            ]
        )
    return rows


def _heavy_hex_server_lines(report: Mapping[str, Any]) -> list[str]:
    if "server_dry_run" not in report:
        return []
    est = report.get("server_quantum_seconds_estimate")
    lines = [f"Server dry run: est_qpu = {'n/a' if est is None else f'{est:.3f} s'}"]
    for basis, check in report["server_dry_run"].items():
        state = check.get("error") or f"{check.get('status')} (decoded={check.get('decoded')})"
        lines.append(f"  {basis}: {state}")
    return lines


def format_heavy_hex_report(report: Mapping[str, Any]) -> str:
    """Human-readable summary of ``gauge-ite heavy-hex``."""

    emb = report["embedding"]
    mode = "SUBMITTED" if report.get("submitted") else "DRY RUN"
    qpu = report.get("qpu_time_estimate_seconds")
    qpu_text = "n/a" if qpu is None else f"~{qpu:.3f} s"
    lines = [
        f"Heavy-hex {mode} — {report['backend']} "
        f"({emb['spins']} spins, beta={report['beta']:g}, input={report['input']}, "
        f"gate_order={report['gate_order']})",
        f"Patch: {emb['qubits']} qubits, {emb['bonds']} bonds, cycle_rank={emb['cycle_rank']}, "
        f"2q_gates={emb['two_qubit_gates']}, dynamic={'yes' if report['dynamic'] else 'no'}, "
        f"shots={report['shots']}, readout_cal={'on' if report.get('readout_calibration') else 'off'}, "
        f"est_qpu={qpu_text}",
    ]
    avoided = emb.get("avoided_faulty") or {}
    if avoided.get("qubits") or avoided.get("couplers"):
        lines.append(
            f"Avoided faulty: {len(avoided.get('qubits', []))} qubit(s), "
            f"{len(avoided.get('couplers', []))} coupler(s)"
        )
    headers = ["basis", "qubits", "depth", "2q", "swaps", "dynamic", "qpu_est", "status"]
    lines.extend(["", _aligned_table(headers, _heavy_hex_plan_rows(report["plans"]))])
    preds = report.get("predictions") or {}
    if "energy" in preds:
        fluxes = ", ".join(f"{item['expected']:.4f}" for item in preds.get("cycle_fluxes", []))
        suffix = f"  |  cycle fluxes = [{fluxes}]" if fluxes else ""
        lines.append(f"\nPlanted exact: E = {preds['energy']:.6f}{suffix}")
    lines.extend(_heavy_hex_server_lines(report))
    if "run_dir" in report:
        lines.append(f"Run directory: {report['run_dir']}")
    if "analysis" in report:
        lines.extend(["", format_jobs_report(report["analysis"], "analyse")])
    elif "next_step" in report:
        for basis, job_ids in report.get("jobs", {}).items():
            lines.append(f"Submitted {basis}: {', '.join(job_ids)}")
        lines.append(f"Next step: {report['next_step']}")
    return "\n".join(lines)


def _format_mitigation_lines(mit: Any) -> list[str]:
    if not isinstance(mit, Mapping):
        return []
    if "error" in mit:
        return [f"Readout mitigation error: {mit['error']}"]
    if "direct_energy" not in mit:
        return []
    lines = [
        f"Mitigated energy ({mit.get('source', 'readout')}): "
        f"{mit['direct_energy']:.6f} +/- {mit['direct_energy_stderr']:.6f} "
        f"(cal +/- {mit.get('direct_energy_calibration_stderr', 0.0):.6f}, "
        f"max |z| = {mit.get('max_abs_z_score', float('nan')):.2f})"
    ]
    cal = mit.get("calibration")
    if isinstance(cal, Mapping):
        corr = cal.get("correlated_flips") or {}
        lines.append(
            f"Same-job cal: mean P(1|0)={cal.get('mean_p1_given_0', 0):.4f}, "
            f"P(0|1)={cal.get('mean_p0_given_1', 0):.4f}, "
            f"flagged flip pairs={corr.get('flagged_count', 0)}"
        )
    return lines


def _format_analysis_report(report: Mapping[str, Any]) -> str:
    lines = [
        f"Analysis — {report['run_id']} ({report['provider']} / {report['backend']})",
        f"Bases: {', '.join(report.get('bases_available', ())) or 'none'}  |  "
        f"shots: {report.get('shots', {})}",
    ]
    if "direct_unconditioned_energy" in report:
        lines.append(
            f"Raw energy: direct = {report['direct_unconditioned_energy']:.6f}, "
            f"class = {report['class_reconstructed_energy']:.6f}, "
            f"closure = {report['absolute_closure_error']:.2e}"
        )
    if "planted_max_abs_z_score" in report:
        lines.append(f"Planted max |z|: {report['planted_max_abs_z_score']:.2f}")
    lines.extend(_format_mitigation_lines(report.get("readout_mitigation")))
    return "\n".join(lines)


def _format_run_list(report: Mapping[str, Any]) -> str:
    rows = [
        [
            run["run_id"],
            run["created_utc"],
            run["backend"],
            _fmt_float(run["beta"]),
            run["shots"],
            ", ".join(f"{basis} {status}" for basis, status in run["jobs"].items()),
            ", ".join(run["counts"]) or "—",
        ]
        for run in report["runs"]
        if "error" not in run
    ]
    headers = ["run", "created (UTC)", "backend", "beta", "shots", "jobs", "counts"]
    lines = [f"Runs in {report['root']}", "", _aligned_table(headers, rows)]
    lines.extend(
        f"Unreadable: {run['run_id']} ({run['error']})" for run in report["runs"] if "error" in run
    )
    return "\n".join(lines)


def _submit_lines(report: Mapping[str, Any]) -> list[str]:
    plan = report["to_submit"]
    if not plan["bases"]:
        return ["Nothing to submit: every basis has a job already."]
    shots, seconds = plan["shots"], plan["qpu_time_estimate_seconds"]
    if len(set(shots.values())) == 1:
        amount = f"{shots[plan['bases'][0]]} shots per basis"
    else:
        amount = " and ".join(f"{number} shots for {basis}" for basis, number in shots.items())
    lines = [
        f"{'Submitted' if report['submitted'] else 'To submit'}: {', '.join(plan['bases'])} "
        f"({plan['jobs']} job(s), {amount}"
        + (f", about {seconds:.1f} s of QPU time)" if seconds is not None else ")")
    ]
    for basis, problems in plan["problems"].items():
        lines.append(f"Problems in {basis}: {'; '.join(problems)}")
    if "next_step" in report:
        lines.append(f"Next step: {report['next_step']}")
    return lines


def format_jobs_report(report: Mapping[str, Any], command: str) -> str:
    """Human-readable summary of ``gauge-ite jobs list|submit|status|fetch|analyse``."""

    if command == "analyse":
        return _format_analysis_report(report)
    if command == "list":
        return _format_run_list(report)
    locality = "local" if report.get("local_backend") else "remote"
    lines = [
        f"Jobs ({command}) — {report['run_id']} "
        f"({report['provider']} / {report['backend']}, {locality})"
    ]
    if "fetched" in report:
        lines.append(f"Fetched this call: {', '.join(report['fetched']) or 'none'}")
    if command == "submit":
        lines.extend(_submit_lines(report))
    rows = [
        [
            basis,
            info.get("status", "—"),
            ", ".join(info.get("job_ids") or ()) or "—",
            info.get("counts") or "—",
            info.get("error") or "",
        ]
        for basis, info in (report.get("jobs") or {}).items()
    ]
    lines.extend(["", _aligned_table(["basis", "status", "job_ids", "counts", "error"], rows)])
    if "analysis" in report:
        lines.extend(["", _format_analysis_report(report["analysis"])])
    return "\n".join(lines)


__all__ = [
    "compiled_plan_html",
    "embedding_html",
    "experiment_result_html",
    "format_dry_run_report",
    "format_heavy_hex_report",
    "format_jobs_report",
    "manifest_html",
    "run_html",
]
