"""Smoke tests of the user layer: example runners, JSON-driven run and bundled data. No PHREEQC or dolfinx needed."""

import ast
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ("engesgaard_1d", "cation_exchange_1d", "front2d_calcite_dolomite", "case4_porosity", "momas2d")


@pytest.mark.parametrize("name", EXAMPLES)
def test_example_folder_and_runner_entry(name):
    folder = ROOT / "examples" / name
    for required in ("README.md", "run.sh", "run.py"):
        assert (folder / required).is_file(), f"{name}: missing {required}"
    tree = ast.parse((folder / "run.py").read_text())
    assert "main" in {n.name for n in tree.body if isinstance(n, ast.FunctionDef)}
    shell = (folder / "run.sh").read_text()
    assert "FI_PROVIDER=tcp" in shell and "OMP_NUM_THREADS=1" in shell and "PY=${PY:-python}" in shell


def test_front2d_example_uses_f2a_and_fast_by_default_and_offers_switches():
    folder = ROOT / "examples" / "front2d_calcite_dolomite"
    runner = (folder / "run.py").read_text()
    for flag in ("--no-f2a", "--no-fast", "--resume", "--overwrite"):
        assert f'"{flag}"' in runner
    assert 'history_policy="rebuild" if a.no_f2a else "f2a"' in runner and "fast=not a.no_fast" in runner
    shell = (folder / "run.sh").read_text()
    assert "${RESUME:---overwrite}" in shell and "${EXTRA:-}" in shell


@pytest.mark.parametrize("name", ("engesgaard_1d", "cation_exchange_1d", "momas2d"))
def test_plot_script_present(name):
    assert (ROOT / "examples" / name / "plot.py").is_file()


@pytest.mark.parametrize("name", EXAMPLES)
def test_runner_imports_and_exposes_main(name):
    pytest.importorskip("h5py")
    pytest.importorskip("adaptdg")
    path = ROOT / "examples" / name / "run.py"
    spec = importlib.util.spec_from_file_location(f"example_{name}", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)  # heavy work only happens in main()
    assert callable(module.main)


def test_case4_runner_reports_missing_benchmark_inputs(tmp_path):
    env = {**os.environ, "ASRTM_CASE4_DATA": str(tmp_path / "empty"),
           "PYTHONPATH": os.pathsep.join([str(ROOT / "src"), os.environ.get("PYTHONPATH", "")])}
    done = subprocess.run(
        [sys.executable, str(ROOT / "examples" / "case4_porosity" / "run.py"), "--steps", "1",
         "--output-dir", str(tmp_path / "out")],
        capture_output=True, text=True, env=env)
    assert done.returncode != 0
    assert "ASRTM_CASE4_DATA" in done.stderr and "phreeqc_database.txt" in done.stderr


def _load(name):
    return json.loads((ROOT / name).read_text())


@pytest.mark.parametrize("name", ("problem.json", "numerics.json"))
def test_json_entries_and_sources(name):
    data = _load(name)
    entries = 0
    for group, content in data.items():
        if not isinstance(content, dict):
            continue
        for key, entry in content.items():
            entries += 1
            assert {"default", "unit", "source", "description"} <= set(entry), f"{group}.{key}"
            source = entry["source"]
            if source.startswith("adaptdg:"):  # file of the separate adaptdg package
                assert source.endswith(".py")
            else:
                assert (ROOT / source).is_file(), f"{group}.{key}: {source} does not exist"
    assert entries > 10


def test_numerics_defaults_match_the_glue_defaults():
    from dataclasses import fields

    from asrtm_dg import AdaptivitySettings1D

    numerics = _load("numerics.json")
    adaptivity = {k: v["default"] for k, v in numerics["error_estimator_and_adaptivity"].items()}
    defaults = AdaptivitySettings1D()
    for field in fields(defaults):
        if field.name in adaptivity:
            assert adaptivity[field.name] == getattr(defaults, field.name), field.name
    assert numerics["transport_discretisation"]["sip_penalty"]["default"] == defaults.penalty
    assert numerics["chemistry_coupling"]["positivity"]["default"] == defaults.positivity


def test_bundled_database_and_run_from_json_present():
    assert (ROOT / "data" / "database" / "phreeqc.dat").stat().st_size > 10_000
    assert (ROOT / "run_from_json.py").is_file() and (ROOT / "environment.yml").is_file()
