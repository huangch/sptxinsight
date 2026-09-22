"""Guards for the machine-readable schema that ``sptxinsight schema`` emits.

The schema is the only description of the CLI that external callers get — the
QuPath extension builds its dialogs from it, with no hard-coded flag list. Any
option property a caller needs in order to construct a *valid* command line has
to survive into the JSON, or the caller will emit something Click rejects.
"""

from __future__ import annotations

import json

import click
import pytest
from click.testing import CliRunner

from sptxinsight.cli.cli import cli


@pytest.fixture(scope="module")
def schema() -> dict:
    result = CliRunner().invoke(cli, ["schema"])
    assert result.exit_code == 0, result.output
    return json.loads(result.output)


def _params(schema: dict):
    for name, spec in schema["commands"].items():
        for param in spec["params"]:
            yield name, param


def test_schema_has_the_expected_envelope(schema):
    assert schema["schema_version"] == 1
    assert isinstance(schema["commands"], dict)
    # `schema` excludes itself, so adding options to it never changes callers.
    assert "schema" not in schema["commands"]


def test_every_param_declares_whether_it_counts(schema):
    # A counting option (-v -vv) types as "int" but takes no value. Without
    # this key a caller renders it as a value field, emits `--verbose 0`, and
    # Click answers "Got unexpected extra argument (0)".
    for name, param in _params(schema):
        assert "count" in param, f"{name} {param['flags']} is missing 'count'"
        assert isinstance(param["count"], bool)


def test_counting_options_are_flagged_and_others_are_not(schema):
    counting = {
        (name, tuple(param["flags"]))
        for name, param in _params(schema)
        if param["count"]
    }
    assert ("verify", ("-v", "--verbose")) in counting
    for _name, param in _params(schema):
        if param["count"]:
            # Counting implies an int that must never be given a value.
            assert param["kind"] == "int"
            assert not param["is_flag"]
            assert not param["multiple"]


def test_schema_count_matches_click(schema):
    """The JSON must agree with the live Click objects, not a static list."""
    for name, cmd in cli.commands.items():
        if name == "schema":
            continue
        ctx = click.Context(cmd, info_name=name)
        live = {
            p.name: bool(getattr(p, "count", False))
            for p in cmd.get_params(ctx)
            if p.name != "help"
        }
        emitted = {p["name"]: p["count"] for p in schema["commands"][name]["params"]}
        assert emitted == live


def test_every_param_carries_the_keys_a_form_builder_needs(schema):
    required_keys = {
        "name",
        "kind",
        "required",
        "default",
        "help",
        "multiple",
        "is_flag",
        "count",
        "param_type",
        "flags",
    }
    for name, param in _params(schema):
        missing = required_keys - set(param)
        assert not missing, f"{name} {param['flags']} is missing {sorted(missing)}"
