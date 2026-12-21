# plbuild

`plbuild` builds the process library that [EnsGen](https://github.com/INFLECT-Praenora/EnsembleEvolutionary_Spec), the
evolutionary ensemble generator, loads. It reads a curated list of BioModels models and turns each reaction into a
process: species mapped to a shared vocabulary, compartments mapped to the configured set, rate laws converted to the
library's units, duplicates merged, provenance recorded. The output is `curated.ant`, a restricted Antimony file that
people can also edit by hand.

The specification is `docs/plbuild-spec.md` in
[INFLECT-Praenora/EnsembleEvolutionary_Spec](https://github.com/INFLECT-Praenora/EnsembleEvolutionary_Spec). The spec
changes as we learn what works.

## Status

| Milestone | Content | State |
| --- | --- | --- |
| L0 | Package skeleton, config loading, CLI stubs, CI | done |
| L1 | Fetch and cache, `search` | dropped; models are read from a local `sbml:` file |
| L2 | Reaction extraction and exclusion rules | done |
| L3 | Vocabulary, overrides, species and compartment mapping | done; the entities used are listed in the `curated.ant` header instead of a separate `vocabulary.used.yaml` |
| L4 | Units, compartment factor, stoichiometry scaling | done (see Units below) |
| L5 | Identity keys, merging, writer, report, manifest | done (merging across models added 2026-12-16; see Merging below) |
| L6 | Validation, reconstruction test, first real library | done for one source model: first library from BIOMD0000000427; reconstruction passes on it, on a two-compartment fixture and on a mixed-unit fixture, and fails when a parameter or a stoichiometry is off by a factor; `curated.ant` and `pool.ant` load in EnsGen's parser, non-integer stoichiometry included (checked by hand against the EnsGen DLL, not in CI) |

## What a build writes

| File | Content |
| --- | --- |
| `curated.ant` | The library EnsGen loads: `library.size` entries drawn (seeded) from the curated processes plus the templates. Every entry has a comment block explaining it, so people can read and edit the file. The header lists the vocabulary entities the library uses and those it does not. |
| `pool.ant` | Every candidate the library is drawn from. EnsGen does not load it. |
| `report.json`, `report.html` | Reactions kept and excluded (with reason), unresolved names, and every curated process left out of the library with the drawn templates that can stand in for it, or none (a "gap"). |
| `manifest.json` | Tool version, input and SBML hashes, output hashes, build date. |

## Templates

The generic processes (synthesis, degradation, conversion, Michaelis-Menten, transport, 2X -> Y, X + Y -> Z, and the
linear, activation and inhibition multipliers) are defined in `src/plbuild/templates.py` and written into the library
like any other entry. EnsGen has none built in.

Template parameters start at 1 and are bounded by `bounds.templates` in `plbuild.yaml` (default `[1.0e-6, 1.0e7]`);
Hill coefficients are always bounded 1 to 4. Curated parameters are bounded by `bounds.factor` around their source
value. The EnsGen spec's example range, 1e-3 to 1e3, is too narrow for models whose species are molecule counts.

## Merging

Processes with the same identity key (spec section 10: species with roles and stoichiometry, plus the rate-law form
with parameter names abstracted) become one entry, whether they come from two models or twice from one. The entry
keeps the expression and parameter names of the first source in list order and has a `// @source` line for every
source. Parameters correspond by position in the canonical form, so `kd*B` and `kdeg*B` merge `kd` with `kdeg`. Each
takes the geometric mean of the source values, with bounds `value / bounds.factor` to `value x bounds.factor`
widened to cover every source value / and x 10 (spec section 9). Choices the spec leaves open: a Hill coefficient keeps
the Hill rule ([1, 4] widened to include every source value), and curator bounds from `overrides.yaml` are kept and
only widened as far as the source values need; and a
source value of 0 or less, which only curator bounds allow, is left out of the mean and the bounds.

The reconstruction test rebuilds each source model with its own values, not the merged ones (spec section 12):
`reconstruction.json` lists each model's reactions with their entry and those of their own parameter values that
differ from the entry's, so a reaction merged with another in the same model still counts twice. Every other value
is read from `pool.ant`, so a wrong value there still fails the test. `report.json` and `report.html` count, per model,
the reactions merged into an entry an earlier source had started (`merged`).

## Units

Every curated process gives concentration per library time (`library.time_unit`) in its reference species' unit
(first consumed, else first produced), with each species in its vocabulary `unit`. Source units come from the SBML
unit definitions or, per model, from `units` in `overrides.yaml`; a model with neither has its reactions excluded
with `units`. Conversion follows spec section 8:

1. The compartment factor is removed, or the rate is divided by the compartment volume (`compartment_divided`).
2. If every parameter declares units and every species in the rate law shares the reference species' unit factor,
   the parameter values are converted and the rate law is left as written (`parameters_converted`); plbuild checks
   numerically that this gives the same rate as method 2 and falls back to it otherwise. Otherwise each species X
   becomes X/s_X and the rate is multiplied by k_t * s_ref (`scaled_expression`); parameter values stay as in the
   source. The constants are then folded with sympy, so `6e-5 * (k1 * (T / 1e-6))` is written `60 * k1 * T`; the
   folded form is used only if it gives the same rate as the unfolded one.
3. Other species with a different unit get their stoichiometry multiplied by s_Y/s_ref (`stoichiometry_scaled`),
   so coefficients can be non-integer.

Amounts and masses convert through the entity's `molar_mass` (g/mol), e.g. nM to pg/mL. SBML's `item` is a count
(mole / Avogadro's number), and a `cell` counts as one item. Species used as amounts (hasOnlySubstanceUnits) become
concentration x volume. Bounds are computed after conversion, so curator bounds in `overrides.yaml` are in library
units. The reconstruction test compares the original model, scaled into library units, with the rebuilt one.

## Install and test

```
python -m pip install -e ".[test]"
python -m pytest
```

## Use

```
plbuild --help
plbuild build --config examples/bianconi2012/plbuild.yaml
```

All commands take `--config plbuild.yaml`, which names the vocabulary and overrides files. Every error in these files is
reported as `file:line: message`.

## First library

`examples/bianconi2012/` builds a library from BIOMD0000000427 (Bianconi 2012, EGFR and IGF1R pathway in lung cancer).
That model is also EnsGen's first ground-truth test: simulate it, give EnsGen the noise-free trajectories of all 21
species, and check that the ensemble reproduces them using only processes from this library. The library holds 25 of
the 38 candidates (22 curated + 16 templates), so EnsGen cannot simply rebuild the source model.
