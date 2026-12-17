"""Reading SBML and turning each reaction into a candidate curated process (spec sections 5, 7, 8, 9).

Each reaction is either kept as a Process (with species already mapped to library ids such as ERK_cell) or excluded
with one of the reason codes of spec section 5.
"""
from __future__ import annotations

import math
import random
import re
from dataclasses import dataclass, field
from pathlib import Path

import libsbml
import pint

from .config import Inputs, ModelEntry, ModelOverrides
from .mapping import Mapper, annotations
from .process import Param, Process
from . import units

ALLOWED_FUNCS = {
    libsbml.AST_PLUS, libsbml.AST_MINUS, libsbml.AST_TIMES, libsbml.AST_DIVIDE, libsbml.AST_POWER,
    libsbml.AST_FUNCTION_POWER, libsbml.AST_FUNCTION_EXP, libsbml.AST_FUNCTION_LN, libsbml.AST_FUNCTION_LOG,
    libsbml.AST_FUNCTION_ROOT, libsbml.AST_FUNCTION_ABS,
    libsbml.AST_INTEGER, libsbml.AST_REAL, libsbml.AST_REAL_E, libsbml.AST_RATIONAL, libsbml.AST_NAME,
}
for _n in ("AST_FUNCTION_MAX", "AST_FUNCTION_MIN"):
    if hasattr(libsbml, _n):
        ALLOWED_FUNCS.add(getattr(libsbml, _n))
TIME_TYPES = {libsbml.AST_NAME_TIME, libsbml.AST_FUNCTION_DELAY, libsbml.AST_FUNCTION_PIECEWISE}
HILL_NAME = re.compile(r"^(n|h|nH)(_.*)?$")


@dataclass
class Exclusion:
    reaction: str
    code: str
    detail: str


@dataclass
class ModelResult:
    model_id: str
    name: str
    sbml_path: Path
    n_reactions: int = 0
    processes: list[Process] = field(default_factory=list)
    excluded: list[Exclusion] = field(default_factory=list)
    unresolved: list[dict] = field(default_factory=list)       # species and compartments that did not map
    conversions: list[dict] = field(default_factory=list)      # notes such as compartment_divided
    species_ids: dict[str, str] = field(default_factory=dict)  # SBML species id -> library species id
    # unit factors (spec section 8): library species id -> s_X (None if it cannot be converted), and k_t
    conc_factors: dict[str, float | None] = field(default_factory=dict)
    unit_errors: dict[str, str] = field(default_factory=dict)
    time_factor: float | None = None
    # for the reconstruction test: initial values in library units, volumes in source units
    initial_conc: dict[str, float] = field(default_factory=dict)
    volumes: dict[str, float] = field(default_factory=dict)    # library compartment -> source volume
    merged: int = 0                                              # processes merged into an earlier source's entry


class _Excluded(Exception):
    def __init__(self, code: str, detail: str):
        self.code, self.detail = code, detail


def _walk(ast: libsbml.ASTNode):
    yield ast
    for i in range(ast.getNumChildren()):
        yield from _walk(ast.getChild(i))


def _names(ast: libsbml.ASTNode) -> list[str]:
    seen: list[str] = []
    for n in _walk(ast):
        if n.getType() == libsbml.AST_NAME and n.getName() not in seen:
            seen.append(n.getName())
    return seen


def _rename(ast: libsbml.ASTNode, mapping: dict[str, str]):
    """Rename identifiers in two phases, so a -> b and b -> c cannot chain."""
    tmp = {old: f"__plb{i}__" for i, old in enumerate(mapping)}
    for old, t in tmp.items():
        ast.renameSIdRefs(old, t)
    for old, t in tmp.items():
        ast.renameSIdRefs(t, mapping[old])


def _expand(doc: libsbml.SBMLDocument):
    """Inline function definitions; replace initial assignments by their values (spec section 5, steps 1 and 4)."""
    for option in ("expandFunctionDefinitions", "expandInitialAssignments"):
        props = libsbml.ConversionProperties()
        props.addOption(option, True)
        doc.convert(props)


def _initial_conc(sp: libsbml.Species, model: libsbml.Model) -> float:
    if sp.isSetInitialConcentration():
        return sp.getInitialConcentration()
    vol = model.getCompartment(sp.getCompartment()).getSize()
    return sp.getInitialAmount() / vol if vol else sp.getInitialAmount()


def extract_model(entry: ModelEntry, sbml_path: Path, inputs: Inputs) -> ModelResult:
    doc = libsbml.readSBMLFromFile(str(sbml_path))
    if doc.getNumErrors(libsbml.LIBSBML_SEV_FATAL) or doc.getNumErrors(libsbml.LIBSBML_SEV_ERROR) or doc.getModel() is None:
        raise RuntimeError(f"{sbml_path}: cannot read SBML: {doc.getErrorLog().toString().strip()}")
    _expand(doc)
    model = doc.getModel()
    ov: ModelOverrides | None = inputs.overrides.get(entry.id)
    cfg = inputs.config
    mapper = Mapper(inputs.vocabulary, cfg.compartments)
    res = ModelResult(entry.id, model.getName() or model.getId(), sbml_path, model.getNumReactions())

    # --- things a rate law may not depend on
    dynamic: set[str] = set()
    for r in model.getListOfRules():
        if r.isRate() or r.isAlgebraic():
            if r.isRate():
                dynamic.add(r.getVariable())
            else:
                dynamic.update(_names(r.getMath()))
    for ev in model.getListOfEvents():
        for ea in ev.getListOfEventAssignments():
            dynamic.add(ea.getVariable())
    assign = {r.getVariable(): r.getMath() for r in model.getListOfRules() if r.isAssignment()}

    # --- species and compartments
    comp_map: dict[str, str | None] = {}
    for c in model.getListOfCompartments():
        name, how = mapper.compartment(c, ov, model.getNumCompartments(), entry.default_compartment)
        comp_map[c.getId()] = name
        if name is None:
            res.unresolved.append({"kind": "compartment", "id": c.getId(), "name": c.getName(), "reason": how})
        else:
            res.volumes[name] = c.getSize() if c.isSetSize() else 1.0
    src_units, missing = units.source_units(model, ov.units if ov else {})
    if not missing:
        try:
            res.time_factor = units.time_factor(src_units["time"], cfg.time_unit)
        except (pint.errors.PintError, AttributeError) as e:
            res.unit_errors["time"] = str(e)
    ent_map: dict[str, str | None] = {}
    for sp in model.getListOfSpecies():
        ent, how = mapper.species(sp, ov)
        ent_map[sp.getId()] = ent
        comp = comp_map.get(sp.getCompartment())
        if ent is None:
            res.unresolved.append({"kind": "species", "id": sp.getId(), "name": sp.getName(), "reason": how,
                                   "annotations": annotations(sp)})
        elif comp is not None:
            lib_id = f"{ent}_{comp}"
            res.species_ids[sp.getId()] = lib_id
            s = None
            if not missing:
                e = inputs.vocabulary[ent]
                try:
                    s = units.concentration_factor(src_units["substance"], src_units["volume"], e.unit, e.molar_mass)
                except (pint.errors.PintError, AttributeError) as err:
                    res.unit_errors[lib_id] = str(err)
            res.conc_factors[lib_id] = s
            res.initial_conc[lib_id] = _initial_conc(sp, model) * (s if s is not None else 1.0)

    for rxn in model.getListOfReactions():
        try:
            if ov and rxn.getId() in ov.exclude:
                raise _Excluded("curator_excluded", "listed in overrides.yaml")
            p = _reaction(rxn, model, ov, cfg, res, ent_map, comp_map, assign, dynamic, src_units, missing, inputs)
            res.processes.append(p)
        except _Excluded as e:
            res.excluded.append(Exclusion(rxn.getId(), e.code, e.detail))
    return res


def _reaction(rxn, model, ov, cfg, res, ent_map, comp_map, assign, dynamic, src_units, missing, inputs) -> Process:
    rid = rxn.getId()
    kl = rxn.getKineticLaw()
    if kl is None or kl.getMath() is None:
        raise _Excluded("no_rate_law", "the reaction has no kinetic law")
    original = libsbml.formulaToL3String(kl.getMath())
    ast = kl.getMath().deepCopy()

    # local parameters keep their own names unless they clash with a global symbol
    local: dict[str, float] = {}
    local_units: dict[str, str | None] = {}
    lp_list = kl.getListOfLocalParameters() if model.getLevel() >= 3 else kl.getListOfParameters()
    rename: dict[str, str] = {}
    for lp in lp_list:
        name = lp.getId()
        if model.getElementBySId(name) is not None:
            rename[name] = f"{rid}_{name}"
        local[rename.get(name, name)] = lp.getValue()
        local_units[rename.get(name, name)] = units.unit_text(model, lp.getUnits()) if lp.isSetUnits() else None
    if rename:
        _rename(ast, rename)

    # inline assignment rules (recursively)
    for _ in range(50):
        hits = [n for n in _names(ast) if n in assign and n not in local]
        if not hits:
            break
        for n in hits:
            rule = assign[n]
            bad = [m for m in _names(rule) if m in dynamic] or [1 for x in _walk(rule) if x.getType() in TIME_TYPES]
            if bad:
                raise _Excluded("dynamic_rule", f"assignment rule for '{n}' depends on time or a changing quantity")
            ast.replaceArgument(n, rule)
    else:
        raise _Excluded("dynamic_rule", "assignment rules are circular")

    for node in _walk(ast):
        t = node.getType()
        if t in TIME_TYPES:
            raise _Excluded("time_dependent", f"rate law uses {node.getName() or libsbml.formulaToL3String(node)}")
        if t not in ALLOWED_FUNCS and not node.isNumber() and t not in (libsbml.AST_CONSTANT_E, libsbml.AST_CONSTANT_PI):
            raise _Excluded("unsupported_function", f"rate law uses '{libsbml.formulaToL3String(node)}'")
    names = _names(ast)
    for n in names:
        if n in dynamic and n not in local:
            raise _Excluded("dynamic_parameter", f"'{n}' is changed by an event or a rule")

    # stoichiometry must be fixed
    for ref in list(rxn.getListOfReactants()) + list(rxn.getListOfProducts()):
        if (model.getLevel() < 3 and ref.isSetStoichiometryMath()) or (ref.isSetId() and (
                ref.getId() in dynamic or ref.getId() in assign)):
            raise _Excluded("stoichiometry", f"stoichiometry of {ref.getSpecies()} is set by a rule or event")

    # map species; net stoichiometry decides the roles
    def lib(sid: str) -> str:
        if ent_map.get(sid) is None:
            raise _Excluded("unmapped_species", f"species '{sid}' is not in the vocabulary")
        if comp_map.get(model.getSpecies(sid).getCompartment()) is None:
            raise _Excluded("unmapped_compartment",
                            f"compartment '{model.getSpecies(sid).getCompartment()}' of '{sid}' is not configured")
        return res.species_ids[sid]

    net: dict[str, float] = {}
    order: list[str] = []
    fixed: list[str] = []
    for sign, refs in ((-1, rxn.getListOfReactants()), (1, rxn.getListOfProducts())):
        for ref in refs:
            sp = model.getSpecies(ref.getSpecies())
            if sp.getBoundaryCondition() or sp.getConstant():
                fixed.append(sp.getId())
                continue
            net[sp.getId()] = net.get(sp.getId(), 0.0) + sign * ref.getStoichiometry()
            if sp.getId() not in order:
                order.append(sp.getId())
    for s in order:
        lib(s)
    moving = {s for s in order if net[s] != 0}
    infl_src: list[str] = []
    for s in [*(m.getSpecies() for m in rxn.getListOfModifiers()), *fixed, *order, *names]:
        if model.getSpecies(s) is not None and s not in moving and s not in infl_src:
            infl_src.append(s)
    influencing = [lib(s) for s in infl_src]
    if not moving:
        raise _Excluded("stoichiometry", "the reaction changes no species")

    # units (spec section 8): s_X for every species the reaction touches, k_t for time
    if missing:
        raise _Excluded("units", f"model declares no {', '.join(missing)} units and overrides.yaml gives none")
    if res.time_factor is None:
        raise _Excluded("units", f"cannot convert the time unit: {res.unit_errors.get('time')}")
    kt = res.time_factor
    expr_species = [n for n in names if model.getSpecies(n) is not None]
    s: dict[str, float] = {}
    for sid in [*order, *expr_species]:
        f = res.conc_factors.get(lib(sid))
        if f is None:
            raise _Excluded("units", f"cannot convert the units of '{sid}' to "
                                     f"{inputs.vocabulary[ent_map[sid]].unit}: {res.unit_errors.get(lib(sid))}")
        s[sid] = f
    # species used as amounts (hasOnlySubstanceUnits) in the rate law: amount = concentration x volume
    amount = {sid: model.getCompartment(model.getSpecies(sid).getCompartment()).getSize() for sid in expr_species
              if model.getSpecies(sid).getHasOnlySubstanceUnits()}
    # reference species: first consumed, else first produced (EnsGen rate convention)
    ref_sid = next((x for x in order if net[x] < 0), None) or next(x for x in order if net[x] > 0)
    s_ref = s[ref_sid]

    # compartment factor (spec section 8, step 1)
    ref_comp_src = model.getSpecies(ref_sid).getCompartment()
    removed = _remove_factor(ast, ref_comp_src)
    if removed and ast.getType() == libsbml.AST_TIMES and ast.getNumChildren() == 1:
        ast = ast.getChild(0).deepCopy()
    if not removed:
        vol = model.getCompartment(ref_comp_src).getSize()
        if vol != 1:
            ast = libsbml.parseL3Formula(f"({libsbml.formulaToL3String(ast)})/{vol!r}")
        res.conversions.append({"reaction": rid, "note": "compartment_divided",
                                "detail": f"divided by volume {vol:g}" + (" (no change to the text)" if vol == 1 else "")})
    other_comps = [n for n in _names(ast) if model.getCompartment(n) is not None]
    for c in other_comps:
        ast.replaceArgument(c, libsbml.parseL3Formula(repr(model.getCompartment(c).getSize())))

    # parameters: source values and declared units
    pvals: dict[str, float] = {}
    punits: dict[str, str | None] = {}
    for n in _names(ast):
        if model.getSpecies(n) is not None:
            continue
        if n in local:
            pvals[n], punits[n] = local[n], local_units[n]
        else:
            g = model.getParameter(n)
            if g is None:
                raise _Excluded("unsupported_function", f"unknown symbol '{n}' in rate law")
            pvals[n] = g.getValue()
            punits[n] = units.unit_text(model, g.getUnits()) if g.isSetUnits() else None

    # unit conversion (spec section 8, step 2): method 1 (parameter values) if it applies, else method 2
    scaled = not math.isclose(kt, 1.0) or any(not math.isclose(f, 1.0) for f in s.values()) or \
        any(v != 1 for v in amount.values())
    if scaled:
        sub_ast = _substitute(ast, s, amount, kt * s_ref)
        pfac = _method1(ast, sub_ast, pvals, punits, s, s_ref, amount, kt, src_units)
        if pfac is not None:
            pvals = {n: v * pfac[n] for n, v in pvals.items()}
            res.conversions.append({"reaction": rid, "note": "parameters_converted", "detail": ", ".join(
                f"{n} x {pfac[n]:.6g}" for n in sorted(pfac) if not math.isclose(pfac[n], 1.0)) or "no change"})
        else:
            ast = sub_ast
            simple = units.simplify(sub_ast, set(s))
            if simple is not None and _same_rate(sub_ast, pvals, simple, pvals, s):
                ast = simple
            res.conversions.append({"reaction": rid, "note": "scaled_expression",
                                    "detail": f"species X -> X/s_X, rate x k_t*s_ref = {kt * s_ref:.6g}"})
    params = [_bounds(rid, n, v, ov, cfg.bounds_factor) for n, v in pvals.items()]

    # species with different units in one reaction (spec section 8, step 3)
    def coef(x: str) -> float:
        n = abs(net[x])
        return n if math.isclose(s[x], s_ref) else n * s[x] / s_ref
    consumed = [(lib(x), coef(x)) for x in order if net[x] < 0]
    produced = [(lib(x), coef(x)) for x in order if net[x] > 0]
    stoich_notes = [f"{x}: x {s[x] / s_ref:.6g}" for x in order if net[x] != 0 and not math.isclose(s[x], s_ref)]
    if stoich_notes:
        res.conversions.append({"reaction": rid, "note": "stoichiometry_scaled", "detail": ", ".join(stoich_notes)})

    _rename(ast, {s: res.species_ids[s] for s in _names(ast) if model.getSpecies(s) is not None})
    expr = libsbml.formulaToL3String(ast)

    title = rxn.getName() or rid
    p = Process(
        pid="", kind="curated", title=title,
        consumed=consumed, produced=produced, influencing=influencing, expr=expr, params=params,
        compartments={s: _comp_of(s, res) for s in
                      [*(x for x, _ in consumed), *(x for x, _ in produced), *influencing]},
        identities=_identities(inputs, [x for x, _ in consumed] + [x for x, _ in produced] + influencing),
        sources=[(res.model_id, rid)], original_rate=original,
    )
    return p


def _substitute(ast: libsbml.ASTNode, s: dict[str, float], amount: dict[str, float], factor: float) -> libsbml.ASTNode:
    """Method 2: X -> X/s_X (X*V/s_X for a species used as an amount), whole expression times factor = k_t*s_ref."""
    a = ast.deepCopy()
    subs = {}
    for sid in sorted(_names(a)):
        if sid not in s:
            continue
        v = amount.get(sid, 1.0)
        if math.isclose(s[sid], 1.0) and v == 1:
            continue
        subs[sid] = f"{sid}*{v!r}/{s[sid]!r}" if v != 1 else f"{sid}/{s[sid]!r}"
    tmp = {sid: f"__plbsub_{sid}" for sid in subs}
    _rename(a, tmp)
    for sid, text in subs.items():
        a.replaceArgument(tmp[sid], libsbml.parseL3Formula(text))
    if not math.isclose(factor, 1.0):
        a = libsbml.parseL3Formula(f"{factor!r}*({libsbml.formulaToL3String(a)})")
    return a


def _method1(ast, sub_ast, pvals, punits, s, s_ref, amount, kt, src_units) -> dict[str, float] | None:
    """Method 1: parameter factors, if every parameter declares units, every species in the rate law shares the
    reference species' factor, and the converted rate law agrees numerically with method 2. Else None."""
    if amount and any(v != 1 for v in amount.values()):
        return None
    if any(not math.isclose(s[x], s_ref) for x in _names(ast) if x in s):
        return None
    if any(punits[n] is None for n in pvals):
        return None
    pfac = {}
    for n in pvals:
        f = units.param_factor(punits[n], src_units["substance"], src_units["volume"], src_units["time"], s_ref, kt)
        if f is None:
            return None
        pfac[n] = f
    if not _same_rate(ast, {n: v * pfac[n] for n, v in pvals.items()}, sub_ast, pvals, s):
        return None
    return pfac


def _same_rate(a: libsbml.ASTNode, pa: dict[str, float], b: libsbml.ASTNode, pb: dict[str, float],
               s: dict[str, float]) -> bool:
    """True if two rate laws (with their parameter values) agree within 1e-9 relative at five fixed random states,
    each species X at s_X x 10^u for u uniform in [-1, 1] (library units, around 1 source unit)."""
    rng = random.Random(0)
    species = sorted({x for x in [*_names(a), *_names(b)] if x in s})
    try:
        for _ in range(5):
            env = {x: s[x] * 10 ** rng.uniform(-1, 1) for x in species}
            r1, r2 = units.evaluate(a, {**env, **pa}), units.evaluate(b, {**env, **pb})
            if not math.isclose(r1, r2, rel_tol=1e-9, abs_tol=1e-300):
                return False
    except (ValueError, ZeroDivisionError, OverflowError, KeyError):
        return False
    return True


def _remove_factor(ast: libsbml.ASTNode, name: str) -> bool:
    """Remove `name` if it is a factor of the top-level product. Products may be nested ((V*k)*S), so descend
    through TIMES nodes only; a factor inside a sum or quotient is not top level."""
    if ast.getType() != libsbml.AST_TIMES:
        return False
    for i in range(ast.getNumChildren()):
        ch = ast.getChild(i)
        if ch.getType() == libsbml.AST_NAME and ch.getName() == name:
            ast.removeChild(i)
            return True
        if ch.getType() == libsbml.AST_TIMES and _remove_factor(ch, name):
            if ch.getNumChildren() == 1:
                ast.replaceChild(i, ch.getChild(0).deepCopy(), True)
            return True
    return False


def _comp_of(lib_id: str, res: ModelResult) -> str:
    for comp in sorted(res.volumes, key=len, reverse=True):
        if lib_id.endswith("_" + comp):
            return comp
    raise AssertionError(lib_id)


def _identities(inputs: Inputs, lib_ids: list[str]) -> dict[str, str]:
    out = {}
    for s in lib_ids:
        for comp in inputs.config.compartments:
            if s.endswith("_" + comp):
                ent = inputs.vocabulary.get(s[: -len(comp) - 1])
                if ent and ent.identifiers:
                    out[s] = ent.identifiers[0]
    return out


def _bounds(rid: str, name: str, value: float, ov: ModelOverrides | None, factor: float) -> Param:
    """Spec section 9."""
    if ov and name in ov.bounds:
        lo, hi = ov.bounds[name]
        return Param(name, value, lo, hi, "bounds from overrides.yaml")
    if (ov and name in ov.hill) or HILL_NAME.match(name):
        lo, hi = min(1.0, value), max(4.0, value)
        if value <= 0:
            raise _Excluded("parameter_value", f"Hill coefficient '{name}' = {value}")
        return Param(name, value, lo, hi, "Hill coefficient")
    if value <= 0:
        raise _Excluded("parameter_value", f"parameter '{name}' = {value}; give bounds in overrides.yaml")
    return Param(name, value, value / factor, value * factor)
