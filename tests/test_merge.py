"""Spec 14, L5: merging the same process from several models (sections 9 and 10)."""
from __future__ import annotations

import json
import math
from textwrap import dedent

import pytest
from fixtures import make_inputs, sbml_from_antimony

from plbuild.build import build, validate
from plbuild.config import load_inputs
from plbuild.validate import read_library

M1 = dedent("""\
    model one
      compartment cell = 1
      species A_c in cell = 10, B_c in cell = 0
      J1: A_c -> B_c; k1*A_c
      J2: B_c -> ; kd*B_c
      k1 = 0.5; kd = 0.2
      A_c is "A"; B_c is "B"
    end
    """)

# Same degradation of B as M1 under another parameter name and value; a saturating conversion that must not merge with
# M1's first-order one.
M2 = dedent("""\
    model two
      compartment cell = 1
      species A_c in cell = 4, B_c in cell = 1
      R1: A_c -> B_c; Vm*A_c/(Km + A_c)
      R2: B_c -> ; kdeg*B_c
      Vm = 2; Km = 3; kdeg = 0.8
      A_c is "A"; B_c is "B"
    end
    """)

# Unrelated to both: only C.
M3 = dedent("""\
    model three
      compartment cell = 1
      species C_c in cell = 1
      Q1: -> C_c; ks
      Q2: C_c -> ; kc*C_c
      ks = 1; kc = 0.1
      C_c is "C"
    end
    """)

UNITS = "  units: {substance: item, volume: litre, time: minute}\n"


def _entry(i: int) -> str:
    # make_inputs puts this under its own model entry and dedents by 8 spaces: list items sit at 2, keys at 4
    pad = " " * 12
    return f"  - id: BIOMD000000000{i}\n{pad}sbml: m{i}.xml\n{pad}default_compartment: cell"


def _build(tmp_path, *extra: tuple[int, str]):
    overrides = "".join(f"BIOMD000000000{i}:\n{UNITS}" for i in [1] + [i for i, _ in extra])
    for i, text in extra:
        sbml_from_antimony(text, tmp_path / f"m{i}.xml")
    inputs, _ = make_inputs(tmp_path, M1, overrides=overrides,
                            extra_models=("\n" + " " * 8).join(_entry(i) for i, _ in extra))
    return inputs, build(inputs)


def _by_source(entries, model_reaction):
    return [e for e in entries if model_reaction in [f"{m}:{r}" for m, r in e.sources]]


def test_same_law_merges_and_other_laws_do_not(tmp_path):
    _, res = _build(tmp_path, (2, M2))
    pool = read_library(tmp_path / "out" / "pool.ant")
    deg = _by_source(pool, "BIOMD0000000001:J2")
    assert len(deg) == 1 and sorted(deg[0].sources) == [("BIOMD0000000001", "J2"), ("BIOMD0000000002", "R2")]
    conv1, conv2 = _by_source(pool, "BIOMD0000000001:J1"), _by_source(pool, "BIOMD0000000002:R1")
    assert len(conv1) == len(conv2) == 1 and conv1[0].pid != conv2[0].pid
    assert len([e for e in pool if e.kind == "curated"]) == 3
    assert [r.merged for r in res.results] == [0, 1]


def test_merged_value_is_geometric_mean_with_bounds_covering_sources(tmp_path):
    _build(tmp_path, (2, M2))
    deg = _by_source(read_library(tmp_path / "out" / "pool.ant"), "BIOMD0000000001:J2")[0]
    assert list(deg.params) == ["kd"]          # the first source's expression and names
    assert math.isclose(deg.params["kd"], math.sqrt(0.2 * 0.8))
    lo, hi = deg.bounds["kd"]
    assert lo <= 0.2 / 10 and hi >= 0.8 * 10
    assert lo <= 0.4 / 100 * 1.000001 and hi >= 0.4 * 100 / 1.000001   # still the default factor around the mean


def test_ids_stable_when_an_unrelated_model_is_added(tmp_path):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    _build(tmp_path / "a", (2, M2))
    _build(tmp_path / "b", (2, M2), (3, M3))
    ids_a = {e.pid for e in read_library(tmp_path / "a" / "out" / "pool.ant")}
    ids_b = {e.pid for e in read_library(tmp_path / "b" / "out" / "pool.ant")}
    assert ids_a < ids_b and len(ids_b - ids_a) == 2


def test_two_builds_are_byte_identical(tmp_path):
    _build(tmp_path, (2, M2))
    out = tmp_path / "out"
    first = {f: (out / f).read_bytes() for f in ("curated.ant", "pool.ant")}
    manifest = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    build(load_inputs(tmp_path / "plbuild.yaml"))
    assert {f: (out / f).read_bytes() for f in first} == first
    again = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    assert again["outputs_sha256"] == manifest["outputs_sha256"]


def test_both_sources_reconstruct_with_their_own_values(tmp_path):
    inputs, _ = _build(tmp_path, (2, M2))
    checks = {c.name: c for c in validate(inputs)}
    for m in ("BIOMD0000000001", "BIOMD0000000002"):
        assert checks[f"reconstruction {m}"].ok, checks[f"reconstruction {m}"].messages


def test_same_process_twice_in_one_model_counts_twice(tmp_path):
    twice = M1.replace("J2: B_c -> ; kd*B_c", "J2: B_c -> ; kd*B_c\n  J3: B_c -> ; kx*B_c").replace(
        "kd = 0.2", "kd = 0.2; kx = 0.05")
    inputs, _ = make_inputs(tmp_path, twice)
    res = build(inputs)
    assert res.results[0].merged == 1
    checks = {c.name: c for c in validate(inputs)}
    recon = checks["reconstruction BIOMD0000000001"]
    assert recon.ok, recon.messages


def test_report_counts_merged(tmp_path):
    _build(tmp_path, (2, M2))
    rep = json.loads((tmp_path / "out" / "report.json").read_text(encoding="utf-8"))
    assert rep["totals"]["merged"] == 1 and rep["totals"]["kept"] == 4
    assert {m["id"]: m["merged"] for m in rep["models"]} == {"BIOMD0000000001": 0, "BIOMD0000000002": 1}


@pytest.mark.parametrize("kd, expected", [("0.2", 0.2), ("0", 0.0)])
def test_zero_source_value_is_left_out_of_the_mean(tmp_path, kd, expected):
    # zero is accepted only with curator bounds (section 9); it has no logarithm
    sbml_from_antimony(M2.replace("kdeg = 0.8", "kdeg = 0"), tmp_path / "m2.xml")
    overrides = (f"BIOMD0000000001:\n{UNITS}  bounds: {{kd: [0.01, 1]}}\n"
                 f"BIOMD0000000002:\n{UNITS}  bounds: {{kdeg: [0.01, 1]}}\n")
    inputs, _ = make_inputs(tmp_path, M1.replace("kd = 0.2", f"kd = {kd}"), overrides=overrides,
                            extra_models=_entry(2))
    build(inputs)
    deg = _by_source(read_library(tmp_path / "out" / "pool.ant"), "BIOMD0000000001:J2")[0]
    assert math.isclose(deg.params["kd"], expected)
    checks = {c.name: c for c in validate(inputs)}
    for m in ("BIOMD0000000001", "BIOMD0000000002"):
        assert checks[f"reconstruction {m}"].ok, checks[f"reconstruction {m}"].messages
