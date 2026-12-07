"""Source units and conversion factors (spec section 8), computed with pint.

s_X converts source to library concentration for species X (C_lib = s_X * c_src); k_t is the number of source time
units per library time unit. `param_factor` converts a parameter with declared units (method 1); `evaluate` computes a
rate law numerically, used to check that method 1 agrees with method 2 (substitution).
"""
from __future__ import annotations

import math
from functools import lru_cache

import libsbml
import numpy as np
import pint


@lru_cache(maxsize=1)
def registry() -> pint.UnitRegistry:
    ureg = pint.UnitRegistry()
    ureg.define("item = mole / avogadro_number")   # SBML's 'item': a count of entities (molecules)
    ureg.define("cell = item")                     # SBML counts cells as items too
    return ureg


def _unitdef_to_text(ud: libsbml.UnitDefinition) -> str:
    parts = []
    for u in ud.getListOfUnits():
        kind = libsbml.UnitKind_toString(u.getKind())
        factor = u.getMultiplier() * 10 ** u.getScale()
        base = kind if factor == 1 else f"({factor!r}*{kind})"
        exp = u.getExponentAsDouble()
        parts.append(base if exp == 1 else f"{base}**{exp:g}")
    return "*".join(parts) if parts else "dimensionless"


def source_units(model: libsbml.Model, overrides_units: dict[str, str]) -> tuple[dict[str, str], list[str]]:
    """Substance, volume and time units of a model, as pint-readable text. Returns (units, missing keys)."""
    out: dict[str, str] = {}
    attr = {"substance": model.getSubstanceUnits() if model.isSetSubstanceUnits() else "",
            "volume": model.getVolumeUnits() if model.isSetVolumeUnits() else "",
            "time": model.getTimeUnits() if model.isSetTimeUnits() else ""}
    for key in ("substance", "volume", "time"):
        if key in overrides_units:
            out[key] = overrides_units[key]
            continue
        uid = attr[key] or key                      # Level 2 uses unit definitions named substance/volume/time
        ud = model.getUnitDefinition(uid)
        if ud is not None:
            out[key] = _unitdef_to_text(ud)
        elif attr[key] and libsbml.UnitKind_isValidUnitKindString(attr[key], model.getLevel(), model.getVersion()):
            out[key] = attr[key]
    return out, [k for k in ("substance", "volume", "time") if k not in out]


def unit_text(model: libsbml.Model, uid: str) -> str | None:
    """A unit id from a `units` attribute (unit definition or base unit kind) as pint-readable text, or None."""
    if not uid:
        return None
    ud = model.getUnitDefinition(uid)
    if ud is not None:
        return _unitdef_to_text(ud)
    if libsbml.UnitKind_isValidUnitKindString(uid, model.getLevel(), model.getVersion()):
        return uid
    return None


def concentration_factor(substance: str, volume: str, entity_unit: str, molar_mass: float | None = None) -> float:
    """s_X: library concentration = s_X * source concentration. Amount and mass convert through the entity's molar
    mass (g/mol) when it has one. Raises pint errors if the dimensions cannot be matched."""
    ureg = registry()
    q = 1 * ureg(substance) / ureg(volume)
    target = ureg(entity_unit)
    try:
        return float(q.to(target).magnitude)
    except pint.errors.DimensionalityError:
        if molar_mass is None:
            raise
    mm = molar_mass * ureg("g/mol")
    try:
        return float((q * mm).to(target).magnitude)     # amount -> mass
    except pint.errors.DimensionalityError:
        return float((q / mm).to(target).magnitude)     # mass -> amount


def time_factor(source_time: str, library_time: str) -> float:
    """k_t: number of source time units per library time unit."""
    ureg = registry()
    return float((1 * ureg(library_time)).to(ureg(source_time)).magnitude)


def param_factor(param_unit: str, substance: str, volume: str, source_time: str, s: float, kt: float) -> float | None:
    """Method 1: the factor that converts a parameter value from its declared unit to library units, when the unit is
    (source concentration)^a x (source time)^b times a constant; None otherwise. Concentrations scale by s (the
    reference species' factor), time by kt."""
    ureg = registry()
    try:
        u = ureg(param_unit)
        conc = ureg(substance) / ureg(volume)
        time = ureg(source_time)
    except pint.errors.PintError:
        return None
    du, dc, dt = (dict((1 * x).dimensionality) for x in (u, conc, time))
    dims = sorted(set(du) | set(dc) | set(dt))
    A = np.array([[dc.get(d, 0.0), dt.get(d, 0.0)] for d in dims])
    y = np.array([du.get(d, 0.0) for d in dims])
    if not dims:
        a = b = 0.0
    else:
        (a, b), *_ = np.linalg.lstsq(A, y, rcond=None)
        if not np.allclose(A @ np.array([a, b]), y, atol=1e-12):
            return None
        # lstsq gives e.g. 1.0000000000000002; pint < 0.26 treats that as another dimension
        a, b = (int(round(x)) if abs(x - round(x)) < 1e-9 else round(float(x), 9) for x in (a, b))
    try:
        m = float((1 * u).to(conc ** a * time ** b).magnitude)
    except pint.errors.PintError:
        return None
    return m * s ** a * kt ** (-b)


def evaluate(node: libsbml.ASTNode, env: dict[str, float]) -> float:
    """Value of a rate-law AST (the functions extract.ALLOWED_FUNCS admits) with names taken from env."""
    t = node.getType()
    ch = [node.getChild(i) for i in range(node.getNumChildren())]
    ev = lambda n: evaluate(n, env)
    if node.isNumber():
        return float(node.getValue())
    if t == libsbml.AST_NAME:
        return env[node.getName()]
    if t == libsbml.AST_CONSTANT_E:
        return math.e
    if t == libsbml.AST_CONSTANT_PI:
        return math.pi
    if t == libsbml.AST_PLUS:
        return sum(ev(c) for c in ch)
    if t == libsbml.AST_MINUS:
        return -ev(ch[0]) if len(ch) == 1 else ev(ch[0]) - ev(ch[1])
    if t == libsbml.AST_TIMES:
        return math.prod(ev(c) for c in ch)
    if t == libsbml.AST_DIVIDE:
        return ev(ch[0]) / ev(ch[1])
    if t in (libsbml.AST_POWER, libsbml.AST_FUNCTION_POWER):
        return ev(ch[0]) ** ev(ch[1])
    if t == libsbml.AST_FUNCTION_EXP:
        return math.exp(ev(ch[0]))
    if t == libsbml.AST_FUNCTION_LN:
        return math.log(ev(ch[0]))
    if t == libsbml.AST_FUNCTION_LOG:
        return math.log10(ev(ch[0])) if len(ch) == 1 else math.log(ev(ch[1]), ev(ch[0]))
    if t == libsbml.AST_FUNCTION_ROOT:
        return math.sqrt(ev(ch[0])) if len(ch) == 1 else ev(ch[1]) ** (1 / ev(ch[0]))
    if t == libsbml.AST_FUNCTION_ABS:
        return abs(ev(ch[0]))
    if t == getattr(libsbml, "AST_FUNCTION_MAX", None):
        return max(ev(c) for c in ch)
    if t == getattr(libsbml, "AST_FUNCTION_MIN", None):
        return min(ev(c) for c in ch)
    raise ValueError(f"cannot evaluate {libsbml.formulaToL3String(node)}")


def short_number(x: float) -> str:
    """The shortest decimal text within 1e-14 relative of x (so 59.99999999999999 prints as 60), without '+'."""
    for digits in range(1, 18):
        text = f"{x:.{digits}g}"
        if abs(float(text) - x) <= 1e-14 * abs(x):
            break
    if x == 0 or 1e-4 <= abs(x) < 1e15:
        return np.format_float_positional(float(text), trim="-")
    return text.replace("e+", "e")


def simplify(node: libsbml.ASTNode, species: set[str] = frozenset()) -> libsbml.ASTNode | None:
    """Fold the constant factors of a rate law (method 2 leaves k_t*s_ref outside and 1/s_X on every species) into
    one coefficient per term, using sympy's automatic simplification only. None if the law has a part sympy or the
    printer does not handle; the caller checks the result numerically. In products, numbers come first, then
    factors without species (parameters), then species; in sums, terms without species come first."""
    import sympy
    try:
        text = _to_l3(sympy.factor_terms(_to_sympy(node, sympy)), sympy, set(species))
    except (ValueError, TypeError):
        return None
    out = libsbml.parseL3Formula(text)
    return out


def _to_sympy(node: libsbml.ASTNode, sp):
    t = node.getType()
    ch = [_to_sympy(node.getChild(i), sp) for i in range(node.getNumChildren())]
    if t == libsbml.AST_INTEGER:
        return sp.Integer(node.getInteger())
    if t == libsbml.AST_RATIONAL:
        return sp.Rational(node.getNumerator(), node.getDenominator())
    if node.isNumber():
        return sp.Float(float(node.getValue()), 17)
    if t == libsbml.AST_NAME:
        return sp.Symbol(node.getName())
    if t == libsbml.AST_CONSTANT_E:
        return sp.E
    if t == libsbml.AST_CONSTANT_PI:
        return sp.pi
    if t == libsbml.AST_PLUS:
        return sp.Add(*ch)
    if t == libsbml.AST_MINUS:
        return -ch[0] if len(ch) == 1 else ch[0] - ch[1]
    if t == libsbml.AST_TIMES:
        return sp.Mul(*ch)
    if t == libsbml.AST_DIVIDE:
        return ch[0] / ch[1]
    if t in (libsbml.AST_POWER, libsbml.AST_FUNCTION_POWER):
        return ch[0] ** ch[1]
    if t == libsbml.AST_FUNCTION_EXP:
        return sp.exp(ch[0])
    if t == libsbml.AST_FUNCTION_LN:
        return sp.log(ch[0])
    if t == libsbml.AST_FUNCTION_LOG:
        return sp.log(ch[0], 10) if len(ch) == 1 else sp.log(ch[1], ch[0])
    if t == libsbml.AST_FUNCTION_ROOT:
        return sp.sqrt(ch[0]) if len(ch) == 1 else ch[1] ** (1 / ch[0])
    if t == libsbml.AST_FUNCTION_ABS:
        return sp.Abs(ch[0])
    if t == getattr(libsbml, "AST_FUNCTION_MAX", None):
        return sp.Max(*ch)
    if t == getattr(libsbml, "AST_FUNCTION_MIN", None):
        return sp.Min(*ch)
    raise ValueError(libsbml.formulaToL3String(node))


def _to_l3(e, sp, species: set[str]) -> str:
    """sympy expression -> L3 formula text (fully parenthesized; libsbml drops the redundant parentheses)."""
    p = lambda x: _to_l3(x, sp, species)
    rank = lambda a: 0 if a.is_Number else 2 if any(s.name in species for s in a.free_symbols) else 1
    if e.is_Symbol:
        return e.name
    if e.is_Integer:
        return str(int(e))
    if e.is_Rational:
        return f"({e.p}/{e.q})"
    if e.is_Float:
        return short_number(float(e))
    if e is sp.E:
        return "exponentiale"
    if e is sp.pi:
        return "pi"
    if e.is_Add:
        out = ""
        for i, a in enumerate(sorted(e.as_ordered_terms(), key=lambda a: rank(a) == 2)):
            neg = a.could_extract_minus_sign()
            body = p(-a if neg else a)
            out += (("-" if neg else "") + body) if i == 0 else ((" - " if neg else " + ") + body)
        return f"({out})"
    if e.is_Mul:
        if e.could_extract_minus_sign():
            return f"(-{p(-e)})"
        num, den = sp.fraction(e, exact=True)
        if den != 1:
            return f"({p(num)})/({p(den)})"
        factors = [a for a in e.as_ordered_factors() if not (a.is_Number and short_number(float(a)) == "1")]
        factors.sort(key=rank)
        if not factors:
            return "1"
        return "(" + "*".join(p(a) for a in factors) + ")"
    if e.is_Pow:
        return f"({p(e.base)})^({p(e.exp)})"
    name = {sp.exp: "exp", sp.log: "ln", sp.Abs: "abs", sp.Max: "max", sp.Min: "min"}.get(e.func)
    if name is None or (name == "ln" and len(e.args) != 1):
        raise ValueError(str(e))
    return f"{name}(" + ", ".join(p(a) for a in e.args) + ")"
