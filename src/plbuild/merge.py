"""Merging processes that share an identity key (spec sections 9 and 10).

The same process often comes from several models (or twice from one). The merged entry keeps the expression and
parameter names of the first source in list order and lists every source. Each parameter takes the geometric mean of
the source values at its canonical position, with bounds that cover every source value divided and multiplied by 10.
A Hill coefficient keeps the Hill rule instead: [1, 4], widened to include every source value.

Each source's own parameter values are kept (`SourceValues`), renamed to the merged entry's names, because the
reconstruction test rebuilds every source model with its own values (spec section 12).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

from .process import Param, Process

MERGE_WIDEN = 10.0   # merged bounds cover every source value / and x this


@dataclass
class SourceValues:
    """One source reaction as the reconstruction test needs it: its library entry and its own parameter values."""
    model_id: str
    reaction: str
    pid: str
    params: dict[str, float] = field(default_factory=dict)   # merged entry's parameter name -> source value


def merge(groups_in_order: list[Process], factor: float) -> tuple[list[Process], list[SourceValues], dict[str, int]]:
    """Merge processes with equal pid. Input: every curated process in model list order, ids assigned.

    Returns the merged processes (first occurrence order), one SourceValues per input process, and per model id the
    number of its processes that went into an entry another source had already started."""
    first: dict[str, Process] = {}
    members: dict[str, list[Process]] = {}
    for p in groups_in_order:
        if p.pid not in first:
            first[p.pid] = p
            members[p.pid] = []
        members[p.pid].append(p)

    merged_count: dict[str, int] = {}
    sources: list[SourceValues] = []
    out: list[Process] = []
    for pid, base in first.items():
        group = members[pid]
        # every member's values renamed to the base's parameter names, position by position
        renamed = []
        for p in group:
            values = {q.name: q.value for q in p.params}
            names = dict(zip(p.param_order, base.param_order))
            renamed.append({names.get(n, n): v for n, v in values.items()})
        for p, vals in zip(group, renamed):
            for model_id, rxn in p.sources:
                sources.append(SourceValues(model_id, rxn, pid, vals))
        for p in group[1:]:
            for model_id, _ in p.sources:
                merged_count[model_id] = merged_count.get(model_id, 0) + 1
        if len(group) == 1:
            out.append(base)
            continue
        params = [_merge_param(q, [vals[q.name] for vals in renamed if q.name in vals], factor) for q in base.params]
        srcs = [s for p in group for s in p.sources]
        notes = list(base.notes) + [f"Merged from {len(srcs)} source reactions: parameter values are geometric means "
                                    f"of the positive source values; bounds cover each of them / and x {MERGE_WIDEN:g}."]
        out.append(replace(base, params=params, sources=srcs, notes=notes))
    return out, sources, merged_count


def _merge_param(q: Param, values: list[float], factor: float) -> Param:
    # A value of 0 or less (possible only with curator bounds) has no logarithm: the mean and the widening use the
    # positive values, and if there are none the entry keeps the first source's value and bounds.
    values = [v for v in values if v > 0]
    if not values:
        return q
    value = math.exp(sum(math.log(v) for v in values) / len(values))
    if q.meaning == "Hill coefficient":
        return Param(q.name, value, min([1.0] + values), max([4.0] + values), q.meaning)
    if q.meaning == "bounds from overrides.yaml":   # the curator's bounds, widened only as far as the values need
        lo, hi = q.lower, q.upper
    else:
        lo, hi = value / factor, value * factor
    lo = min([lo] + [v / MERGE_WIDEN for v in values])
    hi = max([hi] + [v * MERGE_WIDEN for v in values])
    meaning = q.meaning or f"geometric mean of {len(values)} source values"
    return Param(q.name, value, lo, hi, meaning)
