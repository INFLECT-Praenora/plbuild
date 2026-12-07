"""L2-style extraction: species roles, rate-law preparation, exclusion reason codes, compartment factor."""
import pytest

from plbuild.extract import extract_model
from fixtures import VOCAB, make_inputs


def extract(tmp_path, model, **kw):
    inputs, entry = make_inputs(tmp_path, model, **kw)
    return extract_model(entry, entry.sbml, inputs)


def only(res):
    assert not res.excluded, res.excluded
    assert len(res.processes) == 1
    return res.processes[0]


def code_of(res):
    assert len(res.excluded) == 1, (res.excluded, res.processes)
    return res.excluded[0].code


def test_reactant_product_and_rate_law_only_species(tmp_path):
    p = only(extract(tmp_path, "compartment cell = 1; species A in cell = 1, B in cell, E in cell = 2\n"
                               "J1: A => B; k*A*E\nk = 0.5"))
    assert p.consumed == [("A_cell", 1)] and p.produced == [("B_cell", 1)] and p.influencing == ["E_cell"]
    assert p.expr == "k * A_cell * E_cell"
    assert [(q.name, q.value, q.lower, q.upper) for q in p.params] == [("k", 0.5, 0.005, 50.0)]


def test_enzyme_on_both_sides_is_influencing(tmp_path):
    p = only(extract(tmp_path, "compartment cell = 1; species A in cell = 1, B in cell, E in cell = 2\n"
                               "J1: A + E => B + E; k*A*E\nk = 0.5"))
    assert p.consumed == [("A_cell", 1)] and p.produced == [("B_cell", 1)] and p.influencing == ["E_cell"]


def test_modifier_and_boundary_reactant_are_influencing(tmp_path):
    p = only(extract(tmp_path, "compartment cell = 1; species A in cell = 1, B in cell, $E in cell = 2, C in cell = 1\n"
                               "J1: A + $E => B; k*A*E*C\nk = 0.5"))
    assert p.consumed == [("A_cell", 1)]
    assert sorted(p.influencing) == ["C_cell", "E_cell"]


def test_stoichiometry_is_kept(tmp_path):
    p = only(extract(tmp_path, "compartment cell = 1; species A in cell = 1, B in cell\nJ1: 2 A => B; k*A^2\nk = 1"))
    assert p.consumed == [("A_cell", 2)]


def test_function_definitions_local_parameters_and_rules_are_resolved(tmp_path):
    model = """
        function mm(v, s, km)
          v*s/(km + s)
        end
        model m
          compartment cell = 1; species A in cell = 1, B in cell
          J1: A => B; mm(Vm, A, Km)*f
          Vm = 2; Km = 3
          f := g*2
          g := h + 1
          h = 4
        end
        """
    p = only(extract(tmp_path, model))
    assert "mm" not in p.expr and "f" not in p.expr.split()
    assert {q.name for q in p.params} == {"Vm", "Km", "h"}


def test_compartment_factor_is_removed(tmp_path):
    res = extract(tmp_path, "compartment cell = 2; species A in cell = 1, B in cell\nJ1: A => B; cell*k*A\nk = 1")
    assert only(res).expr == "k * A_cell"
    assert not res.conversions


def test_nested_product_compartment_factor_is_removed(tmp_path):
    res = extract(tmp_path, "compartment cell = 2; species A in cell = 1, B in cell, E in cell = 1\n"
                            "J1: A => B; k*cell*A*E\nk = 1")
    assert only(res).expr == "k * A_cell * E_cell"


def test_rate_without_compartment_factor_is_divided_and_reported(tmp_path):
    res = extract(tmp_path, "compartment cell = 2; species A in cell = 1, B in cell\nJ1: A => B; k*A\nk = 1")
    assert only(res).expr == "k * A_cell / 2"
    assert res.conversions[0]["note"] == "compartment_divided"


@pytest.mark.parametrize("model, code", [
    ("J1: A => B; k*A*time", "time_dependent"),
    ("J1: A => B; k*piecewise(1, A > 1, 0)", "time_dependent"),
    ("J1: A => B; k*sin(A)", "unsupported_function"),
    ("J1: A => B; k*A\nk' = 1", "dynamic_parameter"),
    ("J1: A => B; k*A\nat time > 1: k = 2", "dynamic_parameter"),
    ("J1: A => B; f*A\nf := k*time", "dynamic_rule"),
    ("J1: A => B; k*A\nk = 0", "parameter_value"),
    ("J1: A => Z; k*A\nspecies Z in cell", "unmapped_species"),
])
def test_exclusion_codes(tmp_path, model, code):
    base = "compartment cell = 1; species A in cell = 1, B in cell\nk = 1\n"
    assert code_of(extract(tmp_path, base + model)) == code


def test_unmapped_compartment(tmp_path):
    res = extract(tmp_path, "compartment cytoplasm = 1; compartment nucleus = 1\n"
                            "species A in cytoplasm = 1, B in cytoplasm\nJ1: A => B; k*A\nk = 1", default="cell")
    assert code_of(res) == "unmapped_compartment"
    assert {u["id"] for u in res.unresolved} == {"cytoplasm", "nucleus"}


def test_units_missing_is_excluded(tmp_path):
    res = extract(tmp_path, "compartment cell = 1; species A in cell = 1, B in cell\nJ1: A => B; k*A\nk = 1",
                  overrides="")
    assert code_of(res) == "units"


# ---------------------------------------------------------------- L4: units (spec section 8)

AVOGADRO = 6.02214076e23
IL6_VOCAB = VOCAB + "IL6: {class: molecule, unit: pg/mL, molar_mass: 20900}\nT: {class: cell, unit: cells/uL}\n"


def rate(p, env):
    """Evaluate a library rate law (L3 syntax) with species and parameter values."""
    import libsbml
    from plbuild import units
    return units.evaluate(libsbml.parseL3Formula(p.expr), {**env, **{q.name: q.value for q in p.params}})


def test_minutes_to_hours_by_substitution(tmp_path):
    # k has no declared units: method 2 multiplies the expression by k_t = 60 and keeps k = 0.5
    res = extract(tmp_path, "compartment cell = 1; species A in cell = 1, B in cell\nJ1: A => B; k*A\nk = 0.5",
                  time_unit="hour")
    p = only(res)
    assert [q.value for q in p.params] == [0.5]
    assert p.expr == "60 * k * A_cell"                 # constants folded (was 60 * (k * A_cell))
    assert rate(p, {"A_cell": 2.0}) == pytest.approx(60 * 0.5 * 2.0, rel=1e-12)
    assert [c["note"] for c in res.conversions] == ["compartment_divided", "scaled_expression"]


def test_minutes_to_hours_by_parameter_conversion(tmp_path):
    # k declares 1/minute: method 1 converts it to 30 per hour and leaves the expression alone
    res = extract(tmp_path, "unit min_ = 60 second\nunit per_min = 1/min_\ncompartment cell = 1; species A in cell = 1, B in cell\n"
                            "J1: A => B; k*A\nk = 0.5; k has per_min", time_unit="hour")
    p = only(res)
    assert p.expr == "k * A_cell"
    assert p.params[0].value == pytest.approx(30.0, rel=1e-12)
    assert (p.params[0].lower, p.params[0].upper) == pytest.approx((0.3, 3000.0))
    assert res.conversions[-1]["note"] == "parameters_converted"


def test_nanomolar_to_pg_per_ml_uses_molar_mass():
    from plbuild import units
    # 1 nmol/L x 20900 g/mol = 2.09e-5 g/L = 2.09e4 pg/mL
    assert units.concentration_factor("nmole", "litre", "pg/mL", 20900) == pytest.approx(2.09e4, rel=1e-12)
    # and back: 1 pg/mL of a 20900 g/mol protein in nM
    assert units.concentration_factor("picogram", "millilitre", "nM", 20900) == pytest.approx(1 / 2.09e4, rel=1e-12)
    with pytest.raises(Exception):
        units.concentration_factor("nmole", "litre", "pg/mL")           # no molar mass: cannot convert


MM_MODEL = """\
unit nM = 1e-9 mole / litre
unit nM_per_min = 1e-9 mole / (litre * 60 second)
compartment cell = 1
species IL6 in cell = 5, B in cell = 0
J1: IL6 => B; Vm*IL6/(Km + IL6)
Vm = 2; Km = 3
"""
MM_UNITS = "Vm has nM_per_min; Km has nM\n"


def test_parameter_conversion_and_substitution_agree(tmp_path):
    vocab = VOCAB.replace("B: {class: molecule, unit: item/litre}", "B: {class: molecule, unit: pg/mL, molar_mass: 20900}")
    vocab += "IL6: {class: molecule, unit: pg/mL, molar_mass: 20900}\n"
    kw = dict(vocab=vocab, time_unit="hour",
              overrides="BIOMD0000000001:\n  units: {substance: nmole, volume: litre, time: minute}\n"
                        "  species: {IL6: IL6, B: B}\n")
    (tmp_path / "m1").mkdir()
    (tmp_path / "m2").mkdir()
    m1 = extract(tmp_path / "m1", MM_MODEL + MM_UNITS, **kw)
    m2 = extract(tmp_path / "m2", MM_MODEL, **kw)
    p1, p2 = only(m1), only(m2)
    assert m1.conversions[-1]["note"] == "parameters_converted" and m2.conversions[-1]["note"] == "scaled_expression"
    assert {q.name: q.value for q in p1.params} == pytest.approx({"Vm": 2 * 2.09e4 * 60, "Km": 3 * 2.09e4}, rel=1e-12)
    assert p2.expr == "60 * Vm * IL6_cell / (Km + IL6_cell / 20900)"
    for c in (1.0, 2.09e4, 7.3e5):
        assert rate(p1, {"IL6_cell": c}) == pytest.approx(rate(p2, {"IL6_cell": c}), rel=1e-12)


def test_cell_producing_cytokine_scales_stoichiometry(tmp_path):
    # T cells (cells/uL) burst into 1000 IL6 molecules (pg/mL); the source counts both in item/litre
    res = extract(tmp_path, "compartment cell = 1; species T in cell = 100, IL6 in cell = 0\n"
                            "J1: T => 1000 IL6; k*T\nk = 0.1", vocab=IL6_VOCAB,
                  overrides="BIOMD0000000001:\n  units: {substance: item, volume: litre, time: minute}\n"
                            "  species: {T: T, IL6: IL6}\n")
    p = only(res)
    s_t = 1e-6                                       # 1 item/L = 1e-6 cells/uL
    s_il6 = 20900 / AVOGADRO * 1e12 / 1e3            # 1 item/L -> g/L -> pg/mL
    assert p.consumed == [("T_cell", 1.0)]
    assert p.produced[0][0] == "IL6_cell" and p.produced[0][1] == pytest.approx(1000 * s_il6 / s_t, rel=1e-12)
    assert "stoichiometry_scaled" in [c["note"] for c in res.conversions]
    assert res.initial_conc["T_cell"] == pytest.approx(100 * s_t, rel=1e-12)


def test_simplified_rate_law_with_a_function(tmp_path):
    p = only(extract(tmp_path, "compartment cell = 1; species A in cell = 1, B in cell\nJ1: A => B; k*max(A, 1)\n"
                               "k = 0.5", time_unit="hour"))
    assert p.expr == "60 * k * max(1, A_cell)"
    assert rate(p, {"A_cell": 2.0}) == pytest.approx(60 * 0.5 * 2.0, rel=1e-12)


def test_wrong_simplification_is_not_used(tmp_path, monkeypatch):
    import libsbml
    from plbuild import units
    monkeypatch.setattr(units, "simplify", lambda node, species=(): libsbml.parseL3Formula("61 * k * A"))
    p = only(extract(tmp_path, "compartment cell = 1; species A in cell = 1, B in cell\nJ1: A => B; k*A\nk = 0.5",
                     time_unit="hour"))
    assert p.expr == "60 * (k * A_cell)"
    assert rate(p, {"A_cell": 2.0}) == pytest.approx(60 * 0.5 * 2.0, rel=1e-12)


def test_amount_species_in_a_large_compartment_is_converted(tmp_path):
    res = extract(tmp_path, "compartment cell = 2; substanceOnly species A in cell = 4; species B in cell\n"
                            "J1: A => B; k*A\nk = 0.5")
    p = only(res)
    assert rate(p, {"A_cell": 3.0}) == pytest.approx(0.5 * 3.0 * 2 / 2, rel=1e-12)   # k*amount / volume


def test_unconvertible_units_are_excluded(tmp_path):
    res = extract(tmp_path, "compartment cell = 1; species IL6 in cell = 1, B in cell\nJ1: IL6 => B; k*IL6\nk = 1",
                  vocab=VOCAB + "IL6: {class: molecule, unit: pg/mL}\n",
                  overrides="BIOMD0000000001:\n  units: {substance: item, volume: litre, time: minute}\n"
                            "  species: {IL6: IL6}\n")
    assert code_of(res) == "units" and "pg/mL" in res.excluded[0].detail


def test_curator_excluded(tmp_path):
    res = extract(tmp_path, "compartment cell = 1; species A in cell = 1, B in cell\nJ1: A => B; k*A\nk = 1",
                  overrides="BIOMD0000000001:\n  units: {substance: item, volume: litre, time: minute}\n"
                            "  exclude: [J1]\n")
    assert code_of(res) == "curator_excluded"


def test_hill_coefficient_bounds(tmp_path):
    p = only(extract(tmp_path, "compartment cell = 1; species A in cell = 1, B in cell\n"
                               "J1: A => B; V*A^n_A/(K^n_A + A^n_A)\nV = 1; K = 2; n_A = 6"))
    hill = next(q for q in p.params if q.name == "n_A")
    assert (hill.lower, hill.upper) == (1.0, 6.0)
