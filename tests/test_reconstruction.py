"""Spec 14, L6: reconstruction on small fixture models (the real model is covered in test_bianconi.py)."""
from __future__ import annotations

from textwrap import dedent

import pytest

from fixtures import make_inputs

from plbuild.build import build, validate

TWO_COMPARTMENTS = dedent("""\
    model two
      compartment Blood = 1, Tissue = 3
      species A_b in Blood = 10, A_t in Tissue = 0, B_t in Tissue = 0
      J1: A_b -> A_t; Blood*k1*A_b
      J2: A_t -> A_b; Tissue*k2*A_t
      J3: A_t -> B_t; Tissue*k3*A_t
      J4: B_t -> ; Tissue*k4*B_t
      J5: -> A_b; Blood*k5
      k1 = 0.3; k2 = 0.1; k3 = 0.2; k4 = 0.05; k5 = 0.4
      A_b is "A"; A_t is "A"; B_t is "B"
    end
    """)

# J3 has no compartment factor, so its rate is an amount per time already; plbuild must divide it by Tissue's volume.
NO_FACTOR = TWO_COMPARTMENTS.replace("Tissue*k3*A_t", "k3*A_t")

OVERRIDES = dedent("""\
    BIOMD0000000001:
      units: {substance: item, volume: litre, time: minute}
      compartments: {Blood: blood, Tissue: tissue}
      species: {A_b: A, A_t: A, B_t: B}
    """)


def _build(tmp_path, model):
    inputs, _ = make_inputs(tmp_path, model, overrides=OVERRIDES, compartments="{blood: {}, tissue: {}}",
                            default="tissue")
    res = build(inputs)
    return inputs, res


@pytest.mark.parametrize("model", [TWO_COMPARTMENTS, NO_FACTOR], ids=["with_factor", "no_factor"])
def test_two_compartment_model_reconstructs(tmp_path, model):
    inputs, res = _build(tmp_path, model)
    r = res.results[0]
    assert len(r.processes) == 5 and not r.excluded and not r.unresolved
    checks = {c.name: c for c in validate(inputs)}
    recon = checks["reconstruction BIOMD0000000001"]
    assert recon.ok, recon.messages
    assert "3 species agree" in recon.messages[0]
    text = (tmp_path / "out" / "pool.ant").read_text(encoding="utf-8")
    assert "A_blood in blood" in text and "A_tissue in tissue" in text


def test_no_factor_rate_is_divided_by_volume(tmp_path):
    _, res = _build(tmp_path, NO_FACTOR)
    notes = [c for c in res.results[0].conversions if c["reaction"] == "J3"]
    assert notes and notes[0]["note"] == "compartment_divided" and "divided by volume 3" in notes[0]["detail"]


def test_wrong_parameter_fails_reconstruction(tmp_path):
    inputs, res = _build(tmp_path, TWO_COMPARTMENTS)
    pool = tmp_path / "out" / "pool.ant"
    text = pool.read_text(encoding="utf-8")
    pool.write_text(text.replace("= 0.2\n", "= 0.6\n", 1), encoding="utf-8")   # factor 3 off on k3
    checks = {c.name: c for c in validate(inputs)}
    recon = checks["reconstruction BIOMD0000000001"]
    assert not recon.ok
    assert "differs first at t =" in recon.messages[0]


# Mixed units: T cells (cells/uL) burst into IL6 (pg/mL, via its molar mass); the source counts both in item/litre
# and uses minutes, the library uses hours. I_t is an amount species (hasOnlySubstanceUnits) in a volume-3 tissue.
MIXED = dedent("""\
    model mixed
      compartment Blood = 1, Tissue = 3
      species T_t in Tissue = 5e6, I_b in Blood = 0
      substanceOnly species I_t in Tissue = 0
      J1: T_t => 1000 I_t; Tissue*k1*T_t
      J2: I_t -> I_b; k2*I_t
      J3: I_b -> ; Blood*k3*I_b
      k1 = 0.02; k2 = 0.05; k3 = 0.01
    end
    """)
MIXED_VOCAB = dedent("""\
    IL6: {class: molecule, unit: pg/mL, molar_mass: 20900}
    T: {class: cell, unit: cells/uL}
    """)
MIXED_OVERRIDES = dedent("""\
    BIOMD0000000001:
      units: {substance: item, volume: litre, time: minute}
      compartments: {Blood: blood, Tissue: tissue}
      species: {T_t: T, I_t: IL6, I_b: IL6}
    """)


def _build_mixed(tmp_path):
    inputs, _ = make_inputs(tmp_path, MIXED, overrides=MIXED_OVERRIDES, compartments="{blood: {}, tissue: {}}",
                            default="tissue", vocab=MIXED_VOCAB, time_unit="hour",
                            extra_models="    time_span: 300")
    return inputs, build(inputs)


def test_mixed_unit_model_reconstructs(tmp_path):
    inputs, res = _build_mixed(tmp_path)
    r = res.results[0]
    assert len(r.processes) == 3 and not r.excluded, r.excluded
    notes = {c["note"] for c in r.conversions}
    assert {"scaled_expression", "stoichiometry_scaled"} <= notes
    recon = {c.name: c for c in validate(inputs)}["reconstruction BIOMD0000000001"]
    assert recon.ok, recon.messages
    assert "3 species agree over 0..5 (library time)" in recon.messages[0]


def test_mixed_unit_stoichiometry_off_by_10_fails(tmp_path):
    inputs, res = _build_mixed(tmp_path)
    pool = tmp_path / "out" / "pool.ant"
    lines = pool.read_text(encoding="utf-8").splitlines(keepends=True)
    i = next(k for k, l in enumerate(lines) if l.startswith("J: T_tissue =>"))
    lhs, rest = lines[i].split("=>", 1)
    coef, sp = rest.split(";")[0].split()
    lines[i] = f"{lhs}=> {float(coef) * 10!r} {sp};{rest.split(';', 1)[1]}"
    pool.write_text("".join(lines), encoding="utf-8")
    recon = {c.name: c for c in validate(inputs)}["reconstruction BIOMD0000000001"]
    assert not recon.ok
    assert recon.messages[0].split()[0] in ("I_t", "I_b") and "differs first at t =" in recon.messages[0]
