"""IBM accounts: the token is never shown, and errors are readable. No network, no real token.

The accounts are stored by Qiskit Runtime itself, in a temporary file.
"""

from __future__ import annotations

import json

import pytest
from qiskit.exceptions import QiskitError
from qiskit_ibm_runtime.accounts import management
import requests

from gauge_simulation import accounts
from gauge_simulation.cli import main

TOKEN = "not-a-real-token"


@pytest.fixture(autouse=True)
def account_file(tmp_path, monkeypatch):
    path = tmp_path / "accounts.json"
    monkeypatch.setattr(management, "_DEFAULT_ACCOUNT_CONFIG_JSON_FILE", str(path))
    monkeypatch.setattr(accounts, "getpass", lambda prompt: f" {TOKEN}\n")
    return path


def test_configure_stores_the_account_and_never_shows_the_token(account_file, capsys) -> None:
    options = ["--profile", "lab", "--instance", "crn:made-up", "--no-default"]
    assert main(["configure", "ibm", *options]) == 0
    assert main(["account", "check", "--profile", "lab"]) == 0
    output = capsys.readouterr().out
    assert '"configured": true' in output and "crn:made-up" in output
    assert TOKEN not in output

    stored = json.loads(account_file.read_text(encoding="utf-8"))["lab"]
    assert stored["token"] == TOKEN and stored["instance"] == "crn:made-up"
    assert not stored.get("is_default_account")


def test_check_fails_for_an_unknown_profile(capsys) -> None:
    accounts.configure_ibm_account(token=TOKEN, profile="lab")
    assert main(["account", "check", "--profile", "other"]) == 1
    assert '"configured": false' in capsys.readouterr().out
    assert main(["account", "check"]) == 0  # any profile


@pytest.mark.parametrize("token", ["", "  \n"])
def test_an_empty_token_is_refused(token, account_file, monkeypatch, capsys) -> None:
    monkeypatch.setattr(accounts, "getpass", lambda prompt: token)
    with pytest.raises(SystemExit) as raised:
        main(["configure", "ibm"])
    assert raised.value.code == 2
    assert "token is required" in capsys.readouterr().err
    assert not account_file.exists()


def test_a_saved_profile_is_replaced_only_when_asked(account_file, capsys) -> None:
    accounts.configure_ibm_account(token="the-first-one", profile="lab")
    with pytest.raises(SystemExit) as raised:  # an error of Qiskit, not of this package
        main(["configure", "ibm", "--profile", "lab"])
    assert raised.value.code == 2
    assert "error: Named account (lab) already exists" in capsys.readouterr().err
    assert "the-first-one" in account_file.read_text(encoding="utf-8")

    assert main(["configure", "ibm", "--profile", "lab", "--overwrite"]) == 0
    assert "the-first-one" not in account_file.read_text(encoding="utf-8")


def test_without_a_connection_the_error_says_so(monkeypatch, capsys) -> None:
    def no_network(*args, **kwargs):
        raise requests.exceptions.ConnectionError("Failed to resolve 'iam.cloud.ibm.com'")

    accounts.configure_ibm_account(token=TOKEN, profile="lab")
    monkeypatch.setattr(requests.Session, "send", no_network)
    command = ["heavy-hex", "--backend", "ibm_fez", "--profile", "lab"]
    with pytest.raises(SystemExit) as raised:  # Runtime only says that the token may be wrong
        main(command)
    assert raised.value.code == 2
    assert "ConnectionError: Failed to resolve 'iam.cloud.ibm.com'" in capsys.readouterr().err

    # An error of the connection itself, as qiskit-ionq passes it on when a job is sent.
    monkeypatch.setattr("gauge_simulation.cli._command_heavy_hex", no_network)
    with pytest.raises(SystemExit) as raised:
        main(command)
    assert raised.value.code == 2
    assert "error: Failed to resolve 'iam.cloud.ibm.com'" in capsys.readouterr().err


@pytest.mark.parametrize("kind", [RuntimeError, QiskitError])
def test_the_notes_of_an_error_are_shown_after_its_cause(monkeypatch, capsys, kind) -> None:
    """They can list the jobs that were sent before a command stopped (#28)."""

    def stopped(args) -> int:
        error = kind("no answer")
        error.add_note("Jobs that were sent before this error:\n  runs/one: z QUEUED")
        error.add_note("Do not repeat the command.")
        raise error from TimeoutError("30 s")

    monkeypatch.setattr("gauge_simulation.cli._command_heavy_hex", stopped)
    with pytest.raises(SystemExit) as raised:
        main(["heavy-hex", "--backend", "ibm_fez", "--submit"])
    assert raised.value.code == 2
    cause = " (TimeoutError: 30 s)" if kind is QiskitError else ""
    assert capsys.readouterr().err.endswith(
        f"error: no answer{cause}\nJobs that were sent before this error:\n"
        "  runs/one: z QUEUED\nDo not repeat the command.\n"
    )
