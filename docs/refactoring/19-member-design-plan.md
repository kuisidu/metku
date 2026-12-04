# 19 - Plan: member design with calculation records (WP-10a)

Status: APPROVED by the user 2026-12-04 (all 'one-go approval list' recommendations accepted; 31, 33, 34, 39 decided earlier; 40/41 deferred) (plan before code; nothing implemented). Source: `03-plan.md` WP-10a, `17-wp-verification-matrix.md`, `16-materials-and-records.md`, `14-section-drawing.md`. Written from a read-only inspection; no licensed Eurocode text was read. Every formula/clause mapping below is a **pointer for human review**, not a verified statement of the standard.

> **Rev 5 naming rule (user decision, supersedes earlier text in this file).** Everywhere above/below that says `metku.members`, `members.steel...`, `members.combinations` or `metku.joints`, read: **`metku.design.members`**, **`metku.design.members.steel...`**, **`metku.design.core.combinations`**, **`metku.design.connections`**. Structure-level design is `metku.design.structures` (e.g. `.truss`). Section (cross-section) design is its own module `metku.design.sections`; stability design is in `metku.design.members.<material>.stability`. See sections 3.11-3.15 (new in rev 5) for the structure, MCP, section/member split, request and report. Decision 1 is superseded by decision 33; decision 16 by decision 38.

## 1. Intent and scope

**Intent.** Turn the legacy `metku.structures` member classes into a `metku.members` package whose ULS/SLS checks return `CalculationRecord`s (formula, clause, inputs, result, edition, annex, status `unverified`) instead of bare floats, with the same numbers as today (characterization first) and the design code injected, not imported.

**Why.** WP-5 (every check returns records), WP-12 (Raami uses members), WP-4 (remove `rhs_joints -> structures` upward import), architecture layer `members/joints` above `eurocodes`.

**In scope (steel, EN 1993-1-1, gen1 first, gen2 hook only):**
- cross-section classification (records of the class decision);
- axial tension / compression resistance, bending (y, z), shear (y, z), bending+shear reduction, N+M section interaction;
- flexural buckling (chi, slenderness, curves), torsional/torsional-flexural buckling as today;
- lateral-torsional buckling (Mcr via existing `mcrit`, chi_LT "specific" and general method as implemented);
- beam-column interaction EN 1993-1-1 6.3.3 / 6.3.4 with Annex A and Annex B factors (`kyy`, `kzy`, `kzz`, `kyz`, `Cmy`);
- SLS deflection limits (new; see 3.4);
- **set of members** (RFEM term): a designable member combined from several modelled members (multistorey column, continuous beam, truss chord), manual combination plus optional detection, with estimated, user-overridable buckling lengths (section 3.7);
- tapered (`WebTaperedSteelMember`) and cold-formed (`CFSteelMember`) members as thin subclasses/strategies, same record rules;
- `SteelBeam` (multi-span beam helper) moves to `members`, deflection from its FEM-free solver feeds SLS;
- timber (secondary): relocate and decouple `TimberMember`, records for the checks that exist today (EN 1995-1-1 6.1-6.3 as implemented), no new timber features.

**Out of scope:** joints (WP-10b/c; `end_plate`, `fin_plate`, `column_base`, `rhs_joints` stay put except their import of `SteelMember`), fire (WP-19), fatigue, plastic/second-order global analysis (WP-7), stressed skin and roof truss classes (stay in `structures`/move to `problems` later, WP-13), CLT slab design (only moved if trivial), Annex-B-less alternatives not in the code today, gen2 formulas (hook only, WP-24), reports rendering (WP-5 rest), any change of `validation_status` (WP-20, humans only).

## 2. Current state (read-only inventory)

| File (`metku/structures/...`) | LOC | Role | Problems |
|---|---|---|---|
| `steel/steel_member.py` | 667 | `SteelMember`: forces per section dict, NbRd, Mcr, chi_LT, `check_section(s)`, `check_buckling`, `check_LT_buckling`, `check_beamcolumn`, `design` | bare floats and lists; `verb` prints (violates "logging, never print"); mutable defaults `Lcr=[1.0,1.0]`; utilisation stored in `self.stability`/`sections[..]['utilization']` mutable state; **mutates the profile** (`profile.Ned/Med/Ved` in `check_section`, `check_beamcolumn`); mid-file imports (`HEA`, `RHS`); `check_beamcolumn` returns `[0,0]` early and ignores Mz (`kzy` branch only); `design` returns a single scalar; commented-out legacy code; `_ec3` is the gen1 module accessed by name (`kyy`, `kzy`) - no Protocol |
| `steel/beam.py` | 162 | `SteelBeam` multi-span helper (FEM-free solver) | only max moment/deflection, no records, no SLS limits |
| `steel/tapered_steel_member.py` | 355 | `WebTaperedSteelMember` | duplicates SteelMember logic (`slenderness`, `buckling_strength`, `mcrit`, `check_*`) |
| `steel/cf_steel_member.py` | 86 | `CFSteelMember(SteelMember)` | overrides slenderness/buckling for cold-formed |
| `steel/stressed_skin.py`, `roof_truss.py`, `plates.py` | 565/764/243 | roof/skin design | not member design; out of scope |
| `steel/end_plate_joint.py`, `fin_plate_joint.py`, `column_base_joint.py` | 1663/578/1041 | joints | WP-10c; not touched |
| `timber/timber_member.py` | 1309 (~1.5k incl. blanks) | `TimberMember`: strengths, kmod, tapered/apex checks, buckling, LTB, torsion, perpendicular compression | `from timber_section import *`; ~110 methods in one class; `parent` frame member (`support_kind_at`, `MEdY`/`NEd` pulled from parent: a test pins `m.fmd -> AttributeError` without a parent); parallel lists `ned/myed/...` vs. dict sections in steel; `list_out` aliases for py<3.9; Finnish comments/parameters (`kaava6_55`, `alfa`); mixed naming; `sys.version_info` branches (py>=3.12 only now) |
| `timber/clt_slab.py` | 209 | CLT layers/slab | not a member check |
| `truss.py` | 269 | simple `Truss`/`TrussMember` geometry | stays or moves with WP-13 |

**Consumers.** `raami/frame_member.py` (`SteelFrameMember.member = SteelMember(..., code_edition=GEN1)`, `design()` copies N/Vz/My per node into `member.sections`, calls `member.design(sway)`; `MultiSpanSteelMember`; `TimberFrameMember` is not ported, see `06-frame2d-gap.md`), `eurocodes/gen1/en1993/en1993_1_8/rhs_joints.py` (imports `SteelMember`: the open WP-4 upward import), `cf_steel_member.py`, `stressed_skin.py`, `tests/test_steelmember.py` (legacy path), `tests/characterization/test_characterization_sections_members_cost.py` (class `TestSteelMember`: weight, ncrit, slenderness, buckling_strength, NbRd, Cmy, mcrit; `TestTimber`: kmod, fc0d, fvd, ft90d, kdef; `TestRHSJoint` builds `SteelMember` with `add_section`).

**What exists already (reuse):**
- `metku.common.records` (`CalcInput`, `CalculationRecord`, JSON/Markdown); `metku.common.edition.EurocodeGen`; `metku.eurocodes.common` (`get_code`, `require_same_edition`) - members already require `code_edition` and compare it with the profile.
- gen1 EN 1993-1-1 record functions: `tension_resistance_record`, `compression_resistance_record`, `bending_resistance_record`, `shear_resistance_record`, `slenderness_record`, `buckling_reduction_factor_record`, `buckling_strength_record`.
- `SteelSection.resistance_records()` (N_Rd, M_Rd, V_Rd + utilisation) and `section_class()`.
- `metku/sections/design_codes.py`: `SteelSectionCode` Protocol (classification, buckling reduction, shear_eta) with `get_design_code/set_design_code` (kinds `steel`, `timber` only).

**Gaps:** no records for classification, interaction (6.3.3/6.3.4), LTB, Mcr, beam-column factors, N+M section check, torsion, any timber check, any SLS check; no Protocol for the member-level code functions (`kyy`, `kzy`, `Cmy`/`equivalent_moment_factor`); the section seam covers sections only.

**Known bug interactions (from 03-plan B1-B9):** `Raami.add` rejects `MultiSpanSteelMember` and the `lcr` setter (both touch members; fix inside this WP or WP-12, see decision 7).

## 3. Target API

### 3.1 Layout
```
metku/members/
  __init__.py            # public: SteelMember, TimberMember, SteelBeam, MemberCheckResult
  actions.py             # MemberActions (frozen dataclass): forces at stations
  results.py             # MemberCheckResult, Utilisation helpers
  steel/
    member.py            # SteelMember (checks, thin orchestration)
    checks.py            # pure functions returning records (section, buckling, LTB, interaction)
    tapered.py  cold_formed.py  beam.py
  timber/
    member.py            # TimberMember (strengths, orchestration)
    checks.py            # pure functions with records
    tapered.py           # apex / tapered-beam checks (split from the 1.3k LOC class)
```
`structures/` keeps only what is not moved; no deprecation shims (rule: log in `CHANGELOG.md`).

### 3.2 Member object and actions
- `SteelMember(profile, length, *, code_edition, lcr=(1.0, 1.0), kind=MemberKind.BEAM, ltb=False, symmetry=..., code=None)`; `MemberKind` is a `StrEnum` (`beam/column/truss`); tuples instead of mutable defaults.
- Forces are plain data: `MemberActions` = mapping station `x/L -> StationActions(N, Vy, Vz, T, My, Mz)` (`@dataclass(slots=True, frozen=True)`); units internal N, mm, N*mm. Public boundary may accept `metku.units` quantities, internals floats (project rule).
- No mutation of the profile: checks compute resistances from the profile and take actions as arguments (removes the `profile.Ned/Med` side effects).
- `add_section(...)`/`sections` dict stay as a thin compatibility layer **only inside the rename commit**, then are replaced by `MemberActions` (decision 4); Raami adapts in the same commit.

### 3.3 Check methods and records
All return `MemberCheckResult` (not floats):
```
@dataclass(slots=True)
class MemberCheckResult:
    check: str                      # "section_N_M_V", "flexural_buckling_y", "ltb", "interaction_6_3_3", "sls_deflection"
    station: float | None           # x/L or governing location
    records: list[CalculationRecord]
    utilisation: float              # governing, == max of records' utilisation
    passed: bool                    # utilisation <= allowable
    ...
```
Methods: `check_sections()`, `check_classification()`, `check_flexural_buckling()`, `check_ltb()`, `check_interaction()`, `check_sls(deflection_limits)`, `design()` -> `MemberDesignResult(results, governing, utilisation_max, passed)`; `.to_markdown()`/`.to_dict()` delegate to the records. Legacy scalar helpers (`NbRd`, `buckling_strength()`, `ncrit()`, `slenderness()`, `mcrit()`, `Cmy()`) keep names/values (characterization), implemented over the same record functions so numbers cannot diverge ("record == plain function" tests already exist for the section level).

New record functions go next to the existing ones in gen1 EN 1993-1-1 (`classification_record`, `ltb_reduction_record`, `interaction_6_3_3_record` with the Annex A/B variants selected by a `method` argument, `section_interaction_record`, `shear_bending_reduction_record`), always as a record built on the unchanged plain function. Records carry `edition=gen1`, `annex="FI"` (national annex values via `national_annex`), clause string, status `unverified`.

### 3.4 SLS deflection
New. `check_sls` takes a deflection `d_max` (from FEM/Raami node displacements or `SteelBeam`) and a limit (`L/200`, `L/250`, user value; limits are **user/national-annex inputs**, not hard-coded) and returns a record: `delta`, `delta_lim`, utilisation, clause = user supplied reference. Scope is limited to member-local limits (no frame drift, vibration, ponding).

### 3.5 Design-code injection
- Extend `design_codes.py` with kind `"steel_member"` and a `SteelMemberCode` Protocol (`kyy, kzy, kzz, kyz, equivalent_moment_factor, buckling_*_record, interaction records, beam_column_utility, sway_imperfection`) and `"timber_member"` (`EN 1995-1-1` strengths/kmod/kmod tables as used). `SteelMember(code=None)` resolves through `get_design_code`; the edition argument selects the default provider (`gen1`), `require_same_edition(profile)` stays. This removes direct `get_code(...)` use and lets gen2 plug in without touching members.
- A section whose provider lacks record functions raises `NotImplementedError` (existing behaviour) - member-level checks surface this clearly.
- Edition handling: `code_edition` stays mandatory (existing rule `test_eurocodes_no_default_edition`); records store it; mixed editions raise `EditionMismatchError`.

### 3.6 FEM / Raami feeding
`members` never imports `fem`/`raami` (layering: raami above members). Contract: a Raami member builds `MemberActions` from its `nodal_forces[load_id]` (N, Vz, My today; Vy, Mz, T when 3D arrives in WP-12) and deflections from FEM node results, then calls `member.design(actions, ...)`. `SteelFrameMember.design()` keeps `rmax` and utilisation for the optimizer, plus stores the last `MemberDesignResult` so reports can read records. Timber: the `parent` object is replaced by explicit arguments (a `LateralSupports` dataclass built from `SupportLookup.support_kind_at`; the existing `SupportKind`/`SupportLookup` Protocol is kept), so `TimberMember` works stand-alone and the pinned "fmd needs frame parent" test is converted into a proper missing-actions error.

### 3.7 Set of members (designable member from several modelled members)

**Concept (RFEM term "set of members").** A `MemberSet` is the unit of design when one physical member was modelled as several FE/Raami members: multistorey column split at floors, continuous beam over supports, truss chord with intermediate nodes. Users model differently (split at floors, extra nodes, separate members), so combination is manual first, automatic detection optional.

**Manual combination API (primary).**
```
column = MemberSet.from_members([m1, m2, m3], kind=MemberKind.COLUMN, name="C1")   # user picks, any order
column = MemberSet.chain(m1, m2, m3)                                               # order given = chain order
```
- `from_members` orders and orients the parts itself (end-to-end connectivity via shared nodes/coordinates); `chain` takes the order literally and only validates.
- Validation with clear errors (`MemberSetError` subclasses with the offending member ids and distances): not connected (gap > tolerance), branching (a node with >2 chain members), not collinear (angle > tolerance, default 1 deg; user may allow a `max_kink`), mixed edition, mixed material, mixed `kind`, duplicate member, member orientation flipped (auto-flipped and recorded, not silent).
- Sections may differ along the set (`SectionSegment(x_start, x_end, profile)`); change of profile is allowed, check stations at every change; non-collinear or tapered-with-kink sets are rejected, not approximated.
- Continuous coordinate `s` in [0, L_total] (mm) plus a map `s -> (member, local x)`; set-level `x/L` stations.

**Automatic detection (optional, separate function).** `detect_member_sets(model_members, tolerance=...) -> list[MemberSet]` walks connected collinear chains, proposes sets (never silently applied: returns proposals; the user accepts, edits, or ignores). Same validation as manual. Raami/FEM provide connectivity through a small `MemberGeometry` Protocol (`start`, `end`, `node_ids`, `profile`); `members` itself does not import `raami`.

**Assembling actions.** `MemberSet.actions(results) -> MemberActions` builds N, V, M, T diagrams on the continuous coordinate from member-end/station forces (sign conventions normalised; jumps at joints are kept as stations on both sides so concentrated loads are not smoothed). Checks run on the set: section checks at all stations and profile changes, buckling/LTB/interaction per **design segment** (below), SLS deflection relative to the chord line between set ends/supports (inputs from FEM nodal displacements).

**Design segments.** Division of the set into buckling/LTB segments is governed by *restraints*: `Restraint(s, kind)` with kinds `LATERAL_Y`, `LATERAL_Z`, `TORSION`, `FULL`, `NONE`. Default: restraints at the set ends and at every internal FE node that carries a user-declared or model-derived support (Raami support/brace info via a `RestraintLookup` Protocol, analogous to `SupportLookup`); **an FE node alone is not a restraint**. The user can add/remove restraints freely.

**Smart initial buckling lengths (estimate, never silent).** `estimate_buckling_lengths(set, actions, fem=None) -> BucklingLengthEstimate` gives per axis (y, z) and for LTB: `L_cr`, effective length factor `k = L_cr / L_seg`, and `method`, `confidence`, and `notes`. Methods in preference order:
1. **Elastic critical load from FEM** when a linear-buckling result exists (WP-7 native solver): `L_cr = pi*sqrt(E*I/N_cr)` per segment (Euler inversion), with the note that N_cr is for the whole structure mode, so it is accepted only if the mode involves the set (participation test).
2. **Moment-curvature/inflection-point method** from the member bending moment diagram (and deflected shape if available): locate zero-moment points (inflection points) along each segment; the distance between inflection points (or between inflection point and a support) is the estimated buckling half-wave length for sway-free segments; for multistorey columns this gives per-storey lengths and typically `k` between 0.5 and 1.0. Applied only for axial compression above a threshold; for LTB the same points give the distance between moment-sign changes as the unrestrained length proposal, together with the C1 moment-gradient factor input (`Cmy`/`C1` tabulated factors reused, not new).
3. **Sway indication.** Sway/non-sway flag from relative end displacement of segments (`delta/h` vs a user-set threshold) or the frame's sway amplification (alpha_cr from step 1 if known); reported as an indication with the chosen threshold; user decides.
4. **Fallback:** support-conditions table (pinned-pinned k=1.0, fixed-pinned etc. as in the current `lcr` default) = today's behaviour `[1.0, 1.0]`.

These are engineering estimates (documented as such in docstrings and in `notes`), **not a code-compliant derivation**; conservative rounding (upwards) is the default and the rounding rule is a parameter.

**User-modifiable overrides and provenance.** Every quantity is a `Parameter[T]` = `{value, source: "auto" | "user", method: str | None, estimate: value | None}`:
- `L_cr_y`, `L_cr_z`, `L_cr_LT` (or factors `k_y`, `k_z`, `k_LT`), per segment; restraint list; segment division; sway flag; moment-diagram shape factor (`Cmy`, `CmLT`); the estimate is always computed and kept in `estimate`, the *used* value is `value`. Setting a value marks `source="user"`; `reset_to_estimate()` restores it.
- Each calculation record gets inputs for the used value **and** provenance in `notes`/`intermediates`: e.g. `L_cr,y = 3200 mm (auto: inflection-point method, estimate 3200 mm)` or `(user override; auto estimate was 3000 mm)`. A new optional field on `CalcInput` is **not** added (schema stable); provenance goes in `description` of the input and `notes`; if reviewers want it machine-readable we add `source` later (decision 15).
- Overrides are plain data, saved with the member set (JSON via WP-12 persistence) so a reload gives the same design.

**Backwards compatibility.** Single member = `MemberSet` of one part; `SteelMember(lcr=(...))` becomes a user override with `source="user"`; with no override the first release keeps `[1.0, 1.0]` as `source="default"` unless the user turns on `lcr="auto"` (decision 13). The characterization numbers therefore do not change.

### 3.8 Universal member design (goal clarification)

**Goal.** One facade that designs *any* supported member or member set: it detects material and section type, picks the Eurocode check set, derives smart default length/restraint factors from the actual internal-force results (including self-weight), lets the user override every one of them, and returns records. Sections 3.1-3.7 are the building blocks; this section is the top layer.

**Entry point.**
```
result = design(member_or_set, actions, *, edition=GEN1, checks=None, parameters=None, sls=None)
# result: MemberDesignResult (check set used, parameters used with provenance, results + records)
```
`design()` is a function over a `Designable` Protocol (`MemberLike`/`MemberSet`: profile segments, material, length, restraints), not a method of one class. `SteelMember.design()`/`TimberMember.design()` become thin wrappers that call it.

**Detection and check-set registry.**
- `detect_member_kind(designable) -> MemberKind` reads material (`SteelMaterial`, `StainlessSteel`, `Timber`, later concrete/composite) and section type (I/H, RHS/SHS, CHS, welded, cold-formed, tapered, timber rectangular/tapered/glulam) from the profile/material objects, never from names. A set must be homogeneous; mixed material raises `MemberSetError`.
- `CheckSetRegistry` maps `(material_family, section_family, edition) -> CheckSet`; a `CheckSet` is a list of named `Check` plugins (`Protocol Check: applies(designable, actions) -> bool; run(ctx) -> MemberCheckResult`). Registered defaults: steel (EN 1993-1-1: classification, section N/M/V/interaction, flexural/torsional buckling, LTB, 6.3.3/6.3.4), steel cold-formed (EN 1993-1-3 where code exists), stainless (EN 1993-1-4 **only if** the module exists; else clear error), timber (EN 1995-1-1 checks that exist), fire parts (EN 1993-1-2/1995-1-2) as optional extra check sets when WP-19 provides them. Plugins register through `registry.register(...)` (entry points later), built on the existing `design_codes` seam so gen2 or national providers plug in the same way.
- The chosen check set is visible (`result.check_set.names`, `describe_checks(designable)` before running) and overridable (`checks=[...]` add/remove/replace).
- Unsupported combination -> `UnsupportedMemberError` naming material, section type, edition and the missing check (e.g. "no check set for stainless RHS in gen1: EN 1993-1-4 not implemented"); never a silent fallback to carbon steel.

**Parameters (all `Parameter[T]`, source auto|user, estimate kept).** buckling lengths `L_cr,y`, `L_cr,z`; torsional(-flexural) buckling length `L_cr,T`; LTB: effective-length factors `k_z`, `k_w`, LTB length `L_LT`, load application height (`z_g`: shear centre/top/bottom flange), warping restraint, torsional restraint at ends and intermediate restraints; segment division; support conditions (fixed/pinned/free per axis, rotational spring stiffness optional); sway flag; moment-diagram factors (`C_my`, `C_mz`, `C_mLT`, `C_1`/`C_2`/`C_3`, psi). Everything has an auto estimate (below), a used value, and provenance recorded in the `CalculationRecord` (input description and `notes`: "auto: zero-moment points of self-weight + load case X" / "user override; auto estimate was ...").

**Smart assumptions from internal-force results.** `derive_defaults(designable, actions_by_case)` analyses the M(s), N(s), V(s) curves of *each* load case and of the governing combination, including self-weight (computed from `profile.A * rho * g` as a line load; self-weight M(s) from the FEM result of the self-weight case when available, else the closed-form of the support conditions):
- **Moment-diagram shape per segment:** end-moment ratio psi = M_small/M_large, span/end moment ratio, zero-moment (inflection) points, sign changes, location of max; shape classes: constant, linear (psi), parabolic (UDL), triangular (point load), double curvature.
- **Equivalent moment factors** `C_my`, `C_mz`, `C_mLT` from the same shape data using the existing Annex A/B table functions in gen1 (`equivalent_moment_factor`), instead of the present hard-coded `0.9` sway / end-moment recomputation.
- **Mcr factors `C_1`, `C_2`, `C_3`** from the shape class via the published closed-form / tabulated values for standard moment diagrams (public: e.g. C1 = 1.13 for UDL simply supported, 1.35 for midspan point load, 1.77 for equal end moments reversed, 1.0 for uniform moment), with a general-diagram fallback (numerical interpolation of the published psi formula; below the tabulated precision flagged as estimate).
- **Length factors:** per 3.7 (zero-moment distances, restraint-based segments, FEM critical load when available, sway indicator from relative displacement/alpha_cr). Self-weight is relevant for beams where the load-free diagram would otherwise be used: the estimate uses the *combination actually checked*, falling back to self-weight only when no other action is given (documented so users are not surprised); self-weight also feeds the Mcr load-height default (gravity load on the top flange => destabilising).
- All derived values are *estimates*, listed with method, confidence and the numbers they came from; user-override overrides everything.

### 3.9 Review of current implementation: keep / replace / migrate

**Keep:** gen1 EN 1993-1-1 plain functions and their `*_record` siblings; `SteelSection.resistance_records` and section classification; `EurocodeGen` and `require_same_edition`; `design_codes` seam; `CalculationRecord`; `SupportKind`/`SupportLookup`; numerics of `ncrit`, `slenderness`, `buckling_strength`, `mcrit` (characterization-pinned).

**Replace (modern approach):** mutable member state and prints -> pure functions over frozen dataclasses (`@dataclass(slots=True, frozen=True)`), results as records; untyped lists (`lcr=[1.0,1.0]`, `C=[1.12,0.45,0.525]`, `k=[1,1]`) -> typed `Parameter`/small dataclasses (`BucklingLengths`, `LTBFactors`, `MomentShape`); module-level `get_code` string lookups -> `Protocol` providers through the registry; implicit sway/`Cmy` rules -> derived and recorded; Pydantic v2 only at the boundary (JSON save/load of parameters and overrides, MCP/server input).

| Old (today) | New | Notes |
|---|---|---|
| `SteelMember(profile, length, Lcr=[1,1], ...)` | `design(member, actions, parameters=...)`, `SteelMember` as data holder | `Lcr` factors stay accepted as user overrides |
| `member.lcr` (Raami member property/setter, `lcr` bug B-list) | `Parameter` `k_y`, `k_z` with provenance | setter bug disappears with the redesign |
| `SteelMember.add_section(...)`, `sections` dict, `clear_sections` | `MemberActions` (stations) | Raami adapter in same commit |
| `check_section(s)`, `check_buckling`, `check_LT_buckling`, `check_beamcolumn`, `design` returning floats | `Check` plugins returning `MemberCheckResult` + records | legacy scalars as named helpers |
| `mcrit(C=[1.12,0.45,0.525], k=[1,1], za=0)` | `mcr(profile, L_LT, shape: MomentShape, factors: LTBFactors, load_height)` pure function; C1..C3 from shape | default C values keep old numbers when shape unknown |
| `Cmy(sway, load)` with hard-coded 0.9 | `derive_defaults` -> `C_my` from M(s) shape | old value remains the fallback, source="default" |
| `required_shear_stiffness`, `ncrit_T`, `slenderness_torsional` | pure functions in `checks.py` | no change in numbers |
| `TimberMember` (parent, lists `ned/myed/...`, 110 methods) | `members.timber` check plugins + `LateralSupports` | step 10-11 |
| `CFSteelMember`, `WebTaperedSteelMember` | section-family check sets / strategies | step 9 |
| `SteelBeam` | `members.steel.beam` + SLS feed | step 12 |

### 3.10 Load cases, combinations and limit states

**Current state (read-only findings).**
- Raami: `LoadCase(load_id, loads)` (loads of one source; `load_type` 'DEAD'/live/wind/snow) and `LoadCombination(comb_id, comb_type='ULS'|'SLS'|'ACC', load_cases)` which factors the loads of its cases (leading variable load = first non-dead case) and re-adds them to the frame under `comb_id`. `LoadIDs` is a plain dict of integers (`ULS: 0`, `SLS_Characteristic: 1`, `SLS_Frequent: 2`, `SLS_Quasi_permanent: 3`, `ACC: 4`, `SELF-WEIGHT: 100`), i.e. the limit state is encoded in the integer id, not typed.
- Design today: `SteelFrameMember.design(load_id=LoadIDs['ULS'])` checks **one** combination id per call; `frame.load_ids` loops exist in members (`for load_id in self.frame.load_ids`), utilisation is stored per load id; nothing differentiates ULS vs SLS in the checks (no SLS check exists), no governing-combination report.
- `eurocodes/gen1/en1991/en1991.py`: legacy `Combiner`/`ULSCombiner`/`SLSCombiner` (loads with psi factors, characteristic/frequent/quasi-permanent combinations, reduction factor); no `en1990` module (WP-11 not started). Accidental/fire/seismic: only the `ACC` id exists, nothing uses it.

**Answers to the user's questions.**
1. *Which combinations are in the design?* The user (or WP-11 later) **declares** the combinations; the design takes an explicit selection. Default is "all combinations of the requested limit state"; the user can narrow by name/id/tag or pass explicit ones. The set actually used is listed in the result (`result.combinations_used`), so nothing is implicit.
2. *ULS vs SLS?* Each combination carries a typed `limit_state`; checks declare which limit states they accept (resistance checks: ULS only, deflection checks: SLS only), so a deflection check can never be fed a ULS combination and vice versa (clear error).
3. *Fire/accidental/seismic?* Not in the first implementation; the enum, the selection mechanism and the check-set registry already carry the slots (below), so adding them means adding combination generators and check sets, not changing the API.

**Typed model (in `members`/`common`, no raami/eurocodes import).**
```
class LimitState(StrEnum):   ULS, SLS, FIRE            # what is checked
class CombinationKind(StrEnum):
    ULS_PERSISTENT, ULS_ACCIDENTAL, ULS_SEISMIC,
    SLS_CHARACTERISTIC, SLS_FREQUENT, SLS_QUASI_PERMANENT,
    FIRE                                                  # accidental-type with reduced resistance
@dataclass(slots=True, frozen=True)
class CombinationRef:  id: int | str; name: str; kind: CombinationKind; tags: frozenset[str]; source: str   # "user" | "en1990" | "raami"
```
`CombinationKind.limit_state` is derived (ULS_* -> ULS, SLS_* -> SLS, FIRE -> FIRE). Raami's integer `LoadIDs` map onto it by an adapter table (`0 -> ULS_PERSISTENT`, `1..3 -> SLS_*`, `4 -> ULS_ACCIDENTAL`; self-weight is a load case, not a combination); the integers stay for Raami, no break.

**Actions per combination.**
```
@dataclass(slots=True, frozen=True)
class CombinationActions: ref: CombinationRef; actions: MemberActions         # per member or MemberSet
class ActionsByCombination(Mapping[CombinationRef, MemberActions])           # provider interface
```
`design(member_or_set, actions, ...)` accepts `actions` as a single `MemberActions` (one anonymous combination; backwards compatible) or an `ActionsByCombination`. Envelopes are **derived, not inputs**: when forces are only available as an envelope (max/min per station, no combination names) the call is allowed but the records say `combination="envelope"` and governing-combination reporting is unavailable; per-combination actions are preferred because interaction checks (N+M, 6.3.3/6.3.4) need simultaneously acting forces, which an envelope destroys (documented risk; envelope input flagged with a warning record).

**`design()` selection and reporting.**
```
design(member_or_set, actions_by_combination, *,
       limit_state=LimitState.ULS, combinations=None,   # None = all of that limit state
       include=None, exclude=None, kinds=None, tags=None, sls=SLSLimits(...), ...)
```
- `limit_state` picks which checks run: ULS -> section/buckling/LTB/interaction; SLS -> deflection (and later vibration); FIRE -> hook. Both can be requested together (`limit_state=(ULS, SLS)`) and results stay separated.
- Selection filters: explicit `combinations=[ref|id|name]`, `include`/`exclude` name patterns, `kinds=[...]`, `tags`. Unknown names and empty selections raise a clear error listing what exists.
- Result: `MemberDesignResult.by_combination[ref] -> list[MemberCheckResult]` (full records for each), and `governing: dict[check_name, GoverningResult]` (combination ref, station, utilisation, record) plus `governing_overall`. Records state the combination (`CalcInput` description/notes, `kind`), so the report can trace each number to a combination.
- Deflection comes only from SLS combinations (kind chosen by the user via `SLSLimits.kind`, default characteristic for the limit that the user declares; no hard-coded limit), never from ULS ones.
- Raami `design(load_id)` keeps its signature: it builds the `ActionsByCombination` for the chosen ids (default: all ULS ids present) through the adapter, and keeps the scalar utilisation for the optimizer as the governing value.

**Stopgap before WP-11 (manual combinations).** The user builds combinations explicitly: either with Raami `LoadCombination` (already existing) or with a small `ManualCombination(name, kind, {load_case_name: factor})` helper in `members.combinations` that linearly superposes per-load-case `MemberActions` (valid for linear analysis; documented as such; P-delta needs the combination solved in FEM, so Raami remains the path for non-linear cases). No psi/gamma values are hard-coded here; factors are user-given (clause references go into the record notes as user-supplied).

**WP-11 hook (interface now, generator later).** `CombinationGenerator` Protocol: `generate(load_cases, limit_state, edition, annex) -> list[CombinationDefinition]` (name, kind, factors per load case, leading action). The WP-11 EN 1990 module implements it for gen1 (and national annex through `national_annex`); manual override remains: users can edit, add, remove generated combinations, and every combination records `source` ("en1990" vs "user"). `members` consumes `CombinationRef`s only; it never needs to know which generator produced them.

**Deferred (hooks only).**
- *Accidental (ULS_ACCIDENTAL):* kind exists, combinations selectable like any other; no extra checks in the first release beyond running ULS checks with the accidental combination (partial factors for accidental situations are the user's/WP-11's responsibility; a check set may declare `gamma_M` set per situation through the code provider, not hard-coded).
- *Fire (FIRE):* needs a combination from the accidental/fire rule (WP-11) **and** reduced material properties/resistance (EN 1993-1-2 / EN 1995-1-2, WP-19: charring, temperature-dependent fy/E). Hook: `FIRE` check sets register in the registry (3.8) with a `FireExposure` parameter object (time, curve, protection); not implemented now; `design(limit_state=FIRE)` raises `UnsupportedMemberError` naming the missing module.
- *Seismic:* kind reserved; no checks, no generator; same error path.
- *Vibration/long-term SLS (creep):* not in scope; timber `kdef` handling stays as today.

### 3.11 Module structure: the `metku.design` package (rev 5, user decision)

**Existing state.** `metku/design/` already exists as a small legacy package (`cross_section.py` 21 LOC, `steel_section.py` 70 LOC: a `SteelSection(CrossSection)` dataclass with N/M/V resistance properties over `en1993_1_1`; imported only by `tests/test_steel_section.py`). It overlaps `metku.sections.steel`. `metku/mcp_server/` also exists (Pydantic `models.py`, pure `tools.py` incl. `check_section`, `server.py`).

**Target layout.**
```
metku/design/
  api/                   # Pydantic v2 request/response models + JSON schema (the public boundary)
  core/                  # Parameter, LimitState/CombinationKind, CombinationRef, selection, results, errors, registry
  sections/              # SECTION design: EN 1993-1-1 section 6.2 (classification, N, M, V, interaction)  [+ timber later]
  members/
    member_set.py        # MemberSet (connected + continuous only)
    estimation/          # moment-shape analysis, smart buckling-length defaults
    steel/               # steel member design: stability (6.3), beam-column interaction, slenderness, SLS
      stability/         #   flexural, torsional, LTB, interaction - separate from section checks
    timber/              # later (WP-10a step 10-11)
  structures/            # structure-level design orchestrating members + connections
    truss.py             #   plane truss design (members, sets, joints) - WP-13 move
    (frame.py, roof.py later)
  connections/           # joints: toolbox (WP-10b) + standard-guided joints (WP-10c)
    toolbox/  rhs_joints.py  end_plate.py  fin_plate.py  column_base.py
```
`metku.design` is a **thin application layer above the domain**: it consumes `sections`, `materials`, `eurocodes` and plain result data (forces, displacements); it never imports `raami`, `framefem/fem` or `optimization`. Raami (and any other solver front end) calls design through the adapter protocols (`MemberGeometry`, `ActionsByCombination`, `StructureModel`), so there is no cycle: `problems > raami > design > sections|eurocodes > materials`; `mcp_server` sits above everything and only calls `design.api`.

**What happens to old packages (migration table).**

| Old | New | When | Notes |
|---|---|---|---|
| `metku.structures.steel.steel_member`, `tapered_steel_member`, `cf_steel_member`, `beam` | `metku.design.members.steel.*` | step 1 (`git mv`), rebuilt in steps 2-9 | |
| `metku.structures.timber.timber_member` | `metku.design.members.timber.*` | step 1 move, steps 10-11 rebuild | |
| `metku.structures.steel.{end_plate_joint,fin_plate_joint,column_base_joint}` | `metku.design.connections.*` | step 1 (`git mv`, code unchanged); rebuilt on toolbox in WP-10b/c | **`metku.joints` is never created** |
| `eurocodes/gen1/en1993/en1993_1_8/rhs_joints.py` | `metku.design.connections.rhs_joints` | step 1 (removes the `eurocodes -> structures` upward import, WP-4 debt) | eurocodes keeps the plain EN 1993-1-8 formulas |
| `metku.structures.truss`, `steel.roof_truss`, `steel.stressed_skin`, `steel.plates` | `metku.design.structures.*` | WP-13 (not 10a); until then stay in `structures` | |
| `metku.structures.timber.clt_slab` | `metku.sections.timber` (CLT is a composite *section*) | step 1 or WP-9 follow-up | decision 34 |
| `metku.design.cross_section`, `metku.design.steel_section` (legacy) | `metku.design.sections` (rebuilt on `sections.steel` + records) | step 4; legacy test characterised first, files then deleted (no shim) | decision 34 |
| `metku.structures` | **deleted** when empty | WP-13 | changelog entry; no shims |
| 03-plan section E names `members`, `joints` | `design.members`, `design.connections`, `design.structures`, `design.sections` | doc update with step 13 | decision 1 superseded |

**Import-linter contracts (replace/extend the current ones).**
1. *Layers* (top to bottom): `metku.optimization_problems` > `metku.raami` > `metku.design` > `metku.sections | metku.eurocodes` > `metku.materials`; `metku.mcp_server` above all (own contract).
2. *Core never imports design or mcp:* forbidden `metku.{units,models,common,materials,sections,eurocodes,framefem,optimization,cost,...}` -> `metku.design`, `metku.mcp_server`.
3. *Design depends on no solver or framework:* forbidden `metku.design` -> `metku.framefem` (later `metku.fem`), `metku.raami`, `metku.optimization`, `metku.optimization_problems`, `metku.examples`, `metku.mcp_server`.
4. *Independence inside design:* `design.sections` imports nothing from `design.members`/`structures`/`connections`; `design.members` may import `design.sections` and `design.core`; `design.connections` and `design.structures` may import `members`; `design.api` only imports pure data models of the others; no `import *` anywhere.
5. *MCP is a thin wrapper:* `metku.mcp_server` may import `metku.design.api` (and `sections`, `raami` for its own model store), never `design.members.*` internals.
The ignore lists only shrink (existing rule); the `rhs_joints -> structures` entry is removed in step 1.

### 3.12 MCP-adaptable from the start

Rules for every public design entry point (enforced by tests):
- **Pydantic v2 models at the boundary** in `metku.design.api` (`DesignRequest`, `DesignResponse`, `SectionDesignRequest/Response`, `MemberSetDefinition`, `StabilityOverrides`, `CombinationSelection`, `DeflectionLimit`, `ReportOptions` (printout only), `PrintoutResponse`); everything JSON-serialisable; JSON Schema available through `Model.model_json_schema()`; internals stay dataclasses/floats (project rule). Units at the boundary use explicit suffixes as the existing MCP server already does (`_mm`, `_mm2`, `_N`, `_kN`, `_kNm`, `_MPa`, `_deg`); conversion happens once in the api layer.
- **Stateless pure functions:** `design(request: DesignRequest) -> DesignResponse` over explicit input; no module-level mutable state, no reading of a hidden model (the existing design-code registry is configuration, resolved from `edition` in the request).
- **Explicit selections by name/id:** members, sets, load cases/combinations, checks, deflection limits are referenced by string names/ids that exist in the request; unknown names raise a structured error listing valid names.
- **Self-contained request:** it carries the members (geometry, profile spec, material, restraints), optional set definitions, and per-combination actions (stations) or references to a model the *MCP layer* holds (the MCP server may keep a named model store, e.g. results from a Raami solve; it resolves references into a full `DesignRequest` before calling `design`). Raami users get `design_request_from_raami(frame, ...)` (in `raami`, not in `design`).
- **Results are data:** `DesignResponse` holds per-target, per-combination check results with `CalculationRecord.to_dict()`, parameters used with provenance, governing summary, skipped checks, warnings; renderers (Markdown, LaTeX, HTML; PDF later) take the response, never recompute.
- **Structured errors:** `DesignError` subclasses (`UnsupportedMemberError`, `MemberSetError`, `SelectionError`, `ParameterError`) with `code`, `message`, `details` (JSON); MCP maps them to tool errors without parsing text.
- **MCP tool sketch** (to be added to `mcp_server/tools.py` after step 8h; thin wrappers, no logic):
  - `design_members(request: DesignRequest) -> DesignResponse` (calls `design.api.design`);
  - `design_sections(request: SectionDesignRequest)` (section-only, replaces/extends the existing `check_section` tool, response backwards compatible);
  - `describe_checks(request)` (which check set would run, which parameters are auto/user);
  - `estimate_buckling_lengths(request)` (estimates + provenance only);
  - `print_design(response, target, format: "text"|"markdown")` (simplified printout, 3.16).
- **Schema snapshot tests:** for every public request/response model a committed JSON-schema snapshot under `tests/design/schema_snapshots/`; a test fails on any diff (intentional changes regenerate snapshots, same procedure as `tool_schemas.json` of the MCP server); a second test asserts every model round-trips `model_validate(model_dump())` and that a golden example request runs end-to-end through the in-process MCP client once step 8j exists.

### 3.13 Section design and member design are separate modules

- **Section design** (`metku.design.sections`): cross-section resistance at a station (EN 1993-1-1 section 6.2 as implemented: classification, N, M(y,z), V(y,z), bending+shear, N+M(+V) section interaction, torsion where present). Input: profile/material, `StationActions`, edition; output: `SectionCheckResult` with records. It has **no** length/restraint parameters and imports nothing from `design.members`.
- **Member design** (`metku.design.members.steel.stability`): flexural buckling (y, z), torsional/torsional-flexural, LTB, beam-column interaction 6.3.3/6.3.4, slenderness, plus SLS deflection. Needs the section resistances as inputs (computed by calling `design.sections` pure functions; they are not reported unless section checks are selected).
- **User choice:** `DesignRequest.checks` is a typed `ChecksSelection(groups=[SECTION, STABILITY, SLS], include=[...], exclude=[...])`; default requested explicitly by the user (no hidden default: the API requires `groups`). Section-only design skips stability completely (no `Parameter` for lengths is needed or reported). Entry points: `design_sections(...)` (section only) and `design(...)` (any combination of groups); a stability-only run is allowed (section resistances computed internally, not reported).
- **Skipped checks are visible:** the response and report contain `skipped: [{group, check, reason}]` (e.g. "stability: not requested by user") so a report cannot silently omit stability.
- **Stability parameters are user-definable (confirmed):** every stability input is a `Parameter` (auto|user): `L_cr,y`, `L_cr,z`, `L_cr,T`, `k_y`, `k_z`, `k_w`, `L_LT`, load height, warping/torsional restraint, support conditions, restraint list and segment division, sway flag, `C_my`, `C_mz`, `C_mLT`, `C_1`-`C_3`, psi, buckling curve selection (where the code allows a choice), imperfection factors if exposed by the provider. The response lists *every* stability input actually used with `source`, `method` and the auto estimate, and the report prints the table; a test enumerates the parameters used by the stability checks and asserts each is overridable via `StabilityOverrides` (no hidden constants).

### 3.14 Design request (user-selected scope)

```
DesignRequest:
  edition: gen1 | gen2;  national_annex: "FI"
  members:  [MemberInput{name, profile_spec, material, nodes/geometry, restraints, parameters?}]
  sets:     [MemberSetDefinition{name, members:[names in chain order]}]   # connected + continuous only
  select:   TargetSelection{members:[names]|"all", sets:[names]|"all"}    # what to design
  actions:  per combination: {combination: CombinationRef, stations per member}   # or model reference (MCP layer)
  combinations: CombinationSelection{limit_state, names|kinds|tags|include|exclude}   # which load cases/combinations (3.10)
  checks:   ChecksSelection{groups:[SECTION|STABILITY|SLS], include, exclude}
  stability: {target_name: StabilityOverrides}
  sls: SLSRequest{limits:[DeflectionLimit{target, denominator (e.g. 300) | absolute_mm, basis: span|cantilever, combination_kind: SLS_*}]}
  report: ReportOptions{format: text|markdown, include_records: bool}      # simplified printout only (3.16)
```
- The user selects **which members/sets to design** (`select`), **which load cases/combinations** (`combinations`; ACC like ULS, per 3.10), and the **deflection limit(s)** (`sls.limits`, e.g. `L/300` with the SLS combination kind). SLS requested without a limit -> `SelectionError` (no hidden default).
- A target may be a member or a set; a member that is part of a selected set is not designed twice (the set wins; the request validates this and says so).
- Response: `results[target][combination] -> checks[]`, `governing[target][check]`, `governing_overall`, `skipped`, `warnings`, `parameters_used`, `combinations_used`.

### 3.15 MemberSet rule (rev 5): connected and continuous only

A `MemberSet` can only be created from members that are **connected** (consecutive parts share an end node or coincide within a numerical tolerance, in sequence) and **continuous** (collinear within a small numerical angle tolerance, no branching, no more than two parts per node, same material, same edition). There is **no mode for unconnected combinations and no "allow kink" option** (replaces the earlier `max_kink`). Violations raise `MemberSetError` with a code and the offending members/nodes (`not_connected`, `branching`, `not_collinear`, `mixed_material`, `duplicate_member`, `release_at_node`). A moment/axial **release (hinge) at an internal node** breaks continuity -> `release_at_node` (the parts must be designed as separate members; decision 39 confirms). Automatic detection (`detect_member_sets`) proposes only sets that satisfy the same rules.

### 3.16 Simplified printout report for the selected member/set (rev 6; full reporting deferred)

**Scope decision (user).** Reporting is its own topic (WP-5 `metku.reports`, later: LaTeX with formulas and clause references, HTML, PDF). WP-10a does **not** build a report framework, a formula catalog, LaTeX/HTML rendering or `metku.reports` code. It delivers only a **simplified printout** for the selected member or member set: `print_design(response, target=None, format="text"|"markdown") -> str`, a thin pure function in `metku.design.report` (module name; the typed result models stay in `design.api`) over the `DesignResponse`. Plain strings, MCP-friendly, no state, no I/O.

Content (per selected member/set; per governing combination, with a compact per-combination table when several were used):
1. **Identity:** member/set id and name, parts of a set in chain order, length, edition and national annex.
2. **Profile and material properties:** profile name, A, Iy, Iz, Wel/Wpl, It, Iw, section class; grade, fy, fu, E, G, gamma_M values used.
3. **Design parameters:** every stability/length parameter used (`L_cr,y`, `L_cr,z`, `L_cr,T`, `k_*`, `L_LT`, load height, restraints, segments, sway flag, Cm/C1-C3) with value, **source auto|user**, method and the auto estimate.
4. **Combinations used:** names, kinds (ULS/ACC/SLS_*), deflection limit(s) with basis.
5. **Results:** table of checks (group, check, station, governing combination, utilisation, pass/fail), governing overall, SLS deflection vs limit.
6. **Skipped checks:** each group/check not run with the reason ("stability: not requested").
7. **Warnings:** envelope input, unsupported items, estimates used.

Records are not re-rendered: the printout may append `CalculationRecord.to_markdown()` output **as is** (already existing) when `include_records=True`; `CalculationRecord` serialisation stays unchanged (JSON/Markdown). No LaTeX, no formula text, no clause prose in WP-10a beyond the existing record `clause` and `formula` strings.

**Tests.** Golden-file text and Markdown printouts for two reference cases only (IPE beam section + stability with one user-overridden `L_cr`; set of 3 members with a skipped stability group); asserts: skipped checks listed, auto/user provenance shown, governing combination named, deterministic output (same response -> identical string), no personal paths or timestamps in output.

**Deferred to the reporting topic (WP-5):** LaTeX-rendered Eurocode checks with formulas and clause references, formula catalog (project-written symbolic formulas, human-reviewed), HTML, PDF, `metku.reports` renderers. Hooks kept: records already carry `formula`, `clause`, inputs and results; the printout is a function of the `DesignResponse`, so a later report can reuse the same data.


## 4. Work breakdown (small commits, in order)

| # | Sub-WP / commit | Content | Depends | Risk |
|---|---|---|---|---|
| 0 | Characterization first | Pin old numerics of **SteelMember** (check_section, check_buckling, check_LT_buckling with Mcr, check_beamcolumn y/z, design rmax, tapered, CF) and **TimberMember** (every `check_*` with a parent stub) on 4-6 representative cases (IPE column/beam, RHS, HEA beam-column sway/non-sway, HEB with LTB, glulam beam, tapered beam), as a new file next to the existing one | none | low; must freeze buggy behaviour as pinned, flagged `# pinned, may be wrong` |
| 1 | `metku.design` package skeleton + migration | Per the migration table in 3.11: create `design.{core,sections,members,connections}`, `git mv` member files to `design.members.{steel,timber}`, joint files and `rhs_joints` to `design.connections` (code unchanged), legacy `design.cross_section/steel_section` kept until step 4, update imports (`raami`, tests), remove the `rhs_joints -> structures` ignore, replace import-linter contracts (3.11), CHANGELOG | 0 | medium: wide import churn; `design.members` and `design.connections` must not import raami/fem |
| 2 | Steel member cleanup (no behaviour change) | Remove profile mutation, mutable defaults, `print` -> `logging`, dead commented code, mid-file imports; `MemberKind`; `MemberActions` introduced beside the old dict | 1 | medium: hidden reliance on profile side effects (`profile.Ned` in `.MRd`) |
| 3 | Design-code seam for members | `SteelMemberCode`/`TimberMemberCode` Protocols, `get_design_code("steel_member")`, members use it | 2 | low-medium |
| 4 | **Section design module** `design.sections` | rebuilt legacy `design.steel_section` on `sections.steel`; section checks (classification, N, M, V, M+V, N+M) return records; `design_sections()` entry point with no stability/length parameters; legacy `design.cross_section/steel_section` characterised then removed; existing `check_section` MCP tool re-pointed (response unchanged) | 2, 3 | low; reuses existing record code |
| 5 | Stability records: buckling | flexural buckling y/z (existing `*_record`), torsional buckling | 4 | low |
| 6 | LTB records | Mcr, lambda_LT, chi_LT (specific + general as implemented) | 5 | **medium-high**: `mcrit` (C1,C2,C3,k, za) correctness is human-reviewed |
| 7 | Interaction records 6.3.3/6.3.4 | kyy/kzy/kzz/kyz with Annex A or B per `method`, `Cmy` table; also fix the `[0,0]` early return and the Mz handling | 5, 6 | **high**: formulas are the core of human sign-off; the Mz gap changes numbers (see decision 3) |
| 8 | `MemberDesignResult` + SLS | aggregation, `check_sls`, Markdown output; Raami adapter keeps `rmax` | 4-7 | low-medium |
| 8a | `Parameter` + `Restraint` + design segments | `Parameter[T]` with auto/user provenance, `Restraint`, segment division on a single member; provenance text in records | 4-7 | low-medium |
| 8b | `MemberSet` manual combination | `from_members`/`chain`, validation errors, continuous coordinate, profile segments, actions assembly | 8a | medium: sign/orientation conventions between FE members |
| 8c | Buckling-length estimator | `estimate_buckling_lengths`: support-table fallback, inflection-point method, sway indicator; FEM critical-load method behind `fem=` (Protocol), overrides and `reset_to_estimate()` | 8b, WP-7 | **high**: heuristic correctness, risk of false confidence; mark as estimate, conservative default |
| 8d | Auto-detection | `detect_member_sets` proposals from `MemberGeometry` Protocol; Raami adapter (`SteelFrameMember`/`MultiSpanSteelMember` -> `MemberGeometry`, `RestraintLookup`) | 8b, WP-12 | medium: differently modelled frames, tolerance choice |
| 3b | `Designable` Protocol + check-set registry + detection | `detect_member_kind`, `CheckSetRegistry`, `Check` Protocol, `UnsupportedMemberError`; steel check set registered over the existing check code (wrapping step 4-7 functions as they land); `design()` facade skeleton | 3 | medium: registry design must not leak into sections; detection from objects only |
| 8e | Moment-shape analysis and defaults | `MomentShape`, `derive_defaults`, C1/C2/C3 from shape (standard diagrams), `C_my/C_mLT` from shape, self-weight load case and load-height default, all as `Parameter`s with provenance; wired into `design()` | 7, 8a, 8c | **high**: Mcr/Cm numbers drive resistance; human review of factor tables |
| 8f | Universal facade complete | `design(member_or_set, actions, ...)` for steel members and sets, wrappers on `SteelMember`/`TimberMember`, `describe_checks`, check-set override, stainless/concrete/composite registered as "unsupported with clear error" until their code exists | 3b, 8a-8e, 10 | medium |
| 8g | Limit states and combinations | `LimitState`, `CombinationKind`, `CombinationRef`, `ActionsByCombination`, selection filters, governing-combination reporting, `ManualCombination` stopgap, `CombinationGenerator` Protocol (no generator), Raami adapter from `LoadIDs`/`LoadCombination`, SLS check restricted to SLS combinations | 4-8, 3b | medium: Raami adapter must keep scalar `design(load_id)` behaviour; envelope-only input path |
| 8h | **Design API (MCP-ready)** | `design.api` Pydantic models (`DesignRequest`, selections, `StabilityOverrides`, `DeflectionLimit`, `DesignResponse`, errors), `design(request)` and `design_sections(request)` facades over steps 4-8g, `ChecksSelection` with skipped-check listing, explicit-name validation, unit-suffix boundary conversion; JSON schema snapshots | 8f, 8g | medium: model design must be stable early (snapshots) and keep internals free of Pydantic |
| 8i | **Simplified printout** | `metku.design.report.print_design(response, target, format="text"|"markdown", include_records=False)`: identity, properties, parameters with auto/user provenance, combinations, utilisation table with governing combination, skipped checks, warnings; no report framework, no LaTeX/HTML/formula catalog (deferred to WP-5) | 8h | low: keep it a thin string function over typed results |
| 8j | **MCP wrapper** | `design_members`, `design_sections`, `describe_checks`, `estimate_buckling_lengths`, `print_design` tools in `mcp_server` (thin), in-process client tests, tool-schema snapshot updated | 8h, 8i | low-medium: keep wrapper free of logic |
| 9 | Tapered and cold-formed | reimplemented on the shared checks (remove duplicated code) | 5-7 | medium: numbers must stay |
| 10 | Timber decouple | split `timber_member.py` into `member.py`, `checks.py`, `tapered.py`; remove `import *`; `LateralSupports` instead of `parent`; Finnish names kept as aliases only if tests need them | 1, 3 | **high**: 1.3k LOC, ~110 methods, many pinned only by the new characterization |
| 11 | Timber records | records for strength checks (6.1.x shear/bending/compression/tension, 6.3 stability as implemented) | 10 | medium: human review per clause |
| 12 | SteelBeam move + SLS feed | `members.steel.beam`, deflection to `check_sls` | 8 | low |
| 13 | Docs + matrix | update `17-wp-verification-matrix.md` (WP-10a row: add the one-vs-ten-member equivalence test and `pytest -m wp_regression` entry; status after each sub-WP), `CODE_MAP.md`, worked-example docs, human checklist | all | low |

Order rationale: preserve numbers first (0), move (1), purge hazards (2), then add records bottom-up (section -> buckling -> LTB -> interaction) so each commit is reviewable against the old values; timber is last because it is the biggest and secondary.

**Cross-WP dependencies:** WP-4 (rhs_joints upward import fixed in 1), WP-5 (record schema, no change), WP-9 (sections API; `SteelSection.resistance_records`), WP-12 (Raami consumes the new API; coordinate in step 1/8 so Raami tests stay green), WP-20 (status changes), WP-10c (joints need `members` for chord forces; they import via Protocol).

## 5. Test procedure per sub-WP

Common rules for every commit: `python -m pytest tests` green (xfail list unchanged or shrinking), `python -m pytest -m wp_regression -q` green, `lint-imports`, `ruff`, `mypy metku` once those gates exist. After each sub-WP re-run the **earlier WP checks** (`pytest -m wp_regression`: WP-3/4/5/6/7/9 intent checks, `tests/characterization`, `tests/materials_sections_eurocodes`, `tests/raami`) and update the matrix status row.

| Sub-WP | Procedure |
|---|---|
| 0 | New characterization tests assert today's numbers (rel 1e-6 on values copied from a run on this commit); no code change; reviewed that cases include Mz=0 and Mz!=0, sway/non-sway, class 1-4 |
| 1 | The same characterization + Raami suites unchanged; Q check `test_wp10_design_import` (`metku.design.members`, `.connections`, `.sections` importable); import-linter contracts of 3.11 pass (`lint-imports`); ARCH tests: `design` imports no raami/framefem/optimization/mcp, core never imports `design`, `structures` has no member/joint modules, `rhs_joints` no longer imports structures |
| 2 | Characterization unchanged; new test: checks do not mutate `profile` (before/after attributes); no `print` (grep-style ARCH test) |
| 3 | `set_design_code("steel_member", fake)` test with a stub provider, as in `test_sections_design_code_injection.py`; default provider resolves lazily |
| 4-7 | For each record function: (a) record `result` == plain function result (exact), (b) JSON round trip, (c) utilisation field == manual division, (d) **hand-calculation tests using public numbers only**: e.g. IPE/HEA profiles from manufacturer tables with fy, E, L chosen so that Ncr, chi, NbRd, Mcr (closed-form for simple cases) can be recomputed independently in the test with plain arithmetic; published worked examples (e.g. open public design guides / university course notes / manufacturer software examples) cited by URL in the docstring; no licensed standard text consulted. (e) property tests: utilisation monotonic in actions, chi in (0,1], interaction reduces to pure N or pure M limits. |
| 7 | additionally: before/after table of beam-column numbers; any deliberate change (Mz handling, `[0,0]` early return) is a separate commit with its own test and a CHANGELOG line |
| 8 | SLS record against closed form (simply supported beam delta = 5qL^4/384EI) and a `SteelBeam` multi-span result; end-to-end Raami portal frame: utilisation equals the pre-WP value |
| 8a | override/provenance unit tests: set a user `L_cr`, record input shows value and "user override; auto estimate was ..."; reset restores; JSON round trip of overrides; default path leaves characterization numbers unchanged |
| 8b | **first test written in this step (TDD): the acceptance test in 5.1** (marked `xfail(strict=True, reason="MemberSet API pending")` until `MemberSet` exists, then the marker is removed); then validation tests, one per error (gap, branch, kink, mixed material/edition, duplicate, flipped orientation recorded); chain ordering independent of input order; **closed-form benchmark: a column split into 3 members gives identical N, M and utilisation to the same column modelled as one member** (also with extra intermediate nodes); continuous beam split at supports reproduces the single-member diagram |
| 8c | hand-calc benchmarks (public closed forms only): (1) **pinned-pinned column**, constant N: estimate `L_cr = L`, `k = 1.0`, N_cr = pi^2 EI/L^2 matches FEM linear buckling within 1 %; (2) **braced multistorey column** (3 storeys, rotational springs at floors / equal moments): zero-moment points give `k` in [0.5, 1.0] per storey and the estimate is not smaller than the Euler value from FEM buckling of the same model beyond a stated tolerance (heuristic must be conservative or flagged); (3) **continuous two-span beam under UDL**: inflection point at the closed-form location (about 0.25 L from the interior support for equal spans, analytic value computed in the test), segment lengths between inflection points; LTB unrestrained-length proposal changes sign at that point; (4) **sway column** (cantilever-like, fixed-free): sway flag set, `k = 2` fallback; (5) overrides win: value from user, estimate still reported; (6) restraint in the model is not assumed from an FE node alone. FEM-based path: the same cases through the native solver (WP-7); skipped without a buckling result. **HUMAN:** acceptability of the heuristic (documented as estimate), thresholds for sway indication, rounding rule |
| 3b | registry tests: steel I/RHS/CHS/welded/cold-formed profile -> expected check set names; timber rectangular/glulam -> timber set; stainless, composite/concrete -> `UnsupportedMemberError` message names material, section, edition and missing check; mixed-material set rejected; `checks=[...]` override adds/removes a check and `describe_checks` shows it; a plugin registered in a test is picked up (no import of eurocodes from `members` core: ARCH test) |
| 8e | **Mcr/C-factor tests (public formulae/tabulated values only):** C1 for uniform moment = 1.0, UDL simply supported ~1.13, midspan point load ~1.35, equal end moments with opposite sign ~2.5 for psi = -1 (values from publicly available design guides, cited in the docstring; exact formula forms asserted at stated precision); `mcr()` reproduces the old `mcrit` number with `C=[1.12,0.45,0.525]`; closed-form Mcr for doubly symmetric I beam, simply supported, uniform moment (textbook formula, independent arithmetic in the test); equivalent moment factor for psi in {1, 0, -1} compared with the published linear formula (0.6 + 0.4 psi, floor 0.4) as an independent check; **self-weight-driven estimate test:** IPE beam, no external load, self-weight only (rho from the material, gravity on the top flange): derived `MomentShape` = parabolic, C1 about 1.13, load height = top flange (destabilising), M_max = w L^2 / 8 with w = A rho g (analytic), estimate recorded with provenance "self-weight"; adding an external point load changes the shape class and the derived values accordingly; user override of `C_1` and `L_LT` wins and the record shows both. **HUMAN:** all factor tables and shape-class thresholds |
| 8f | end-to-end: one call `design(set_of_10, actions)` on steel I-beam, RHS column and timber beam picks the right check set and returns records; legacy `SteelMember.design()` wrapper returns the same utilisation as before (characterization); the 1-beam vs 10-beam equivalence test (5.1) runs through `design()`; JSON round trip of `parameters` (auto/user flags) |
| 8h | **schema snapshots:** one committed JSON-schema snapshot per public request/response model (`DesignRequest`, `DesignResponse`, `SectionDesignRequest/Response`, `StabilityOverrides`, `CombinationSelection`, `DeflectionLimit`, `MemberSetDefinition`, errors); diff fails; every model round-trips `model_validate(model_dump())`; **request selection:** only the named members/sets are designed, a member inside a selected set is not designed twice, unknown names raise `SelectionError` listing valid names, combination and kind filters per 3.10; **deflection limit:** `L/300` on a simply supported beam (analytic 5qL^4/384EI vs limit), SLS requested without a limit raises, limit with ULS combination kind rejected, cantilever basis uses 2L; **section-only vs full design:** `groups=[SECTION]` returns no stability records, no length parameters, and lists stability as skipped; `groups=[STABILITY]` runs without reporting section utilisations; the full run equals the union; the section-only utilisations equal the full-run section utilisations (rel 1e-12); **stability parameters overridable:** parametrised test enumerates every `Parameter` used by the stability checks and overrides each through `StabilityOverrides`, asserting the value is used and `source="user"` in response and report; **statelessness:** same request twice gives identical responses, no module state changed (deep-compare registries before/after); **MemberSet connectivity errors:** gap, branching, kink, mixed material, duplicate, release at node each raise the matching `MemberSetError.code`; no API path creates an unconnected set |
| 8i | golden-file text and Markdown printouts for two reference cases only (3.16): provenance (auto/user), governing combination, skipped checks listed, deterministic output, no paths/timestamps; no LaTeX/HTML tests in this WP |
| 8j | in-process MCP client calls each new tool with a golden `DesignRequest`; tool-schema snapshot (`tool_schemas.json`) regenerated deliberately; the `design_sections` tool returns the same payload as the legacy `check_section` for its existing example; MCP error mapping returns the `DesignError.code` |
| 8g | **selection filter:** with 5 combinations (2 ULS persistent, 1 ULS accidental, 2 SLS) `combinations=None, limit_state=ULS` uses the 3 ULS ones, `kinds=[ULS_PERSISTENT]` 2, `include="*wind*"` by name, `exclude` works, unknown name and empty selection raise errors listing the available names; **ULS vs SLS governing:** a simply supported beam with a combination A (high load, short-term) and B (lower load): the governing ULS combination for M and V utilisation is A, and the governing SLS deflection combination is the one with the larger characteristic deflection (analytic 5qL^4/384EI per combination), reported separately; **deflection only from SLS combos:** passing a ULS combination to the SLS check raises a clear error, and `limit_state=ULS` never produces a deflection record; **governing-combination reporting:** `result.governing[check]` names combination, station, utilisation and equals the maximum over `by_combination`; records carry the combination name in notes; **interaction needs per-combination actions:** same beam-column case once as separate combinations and once as an envelope gives different (envelope more conservative) utilisation and the envelope result carries the warning record; **manual combinations:** `ManualCombination` superposition of two load-case `MemberActions` equals the FEM result of the combined load (linear) at rel 1e-9; **fire/seismic/accidental hooks:** `limit_state=FIRE` raises `UnsupportedMemberError` naming EN 1993-1-2/1995-1-2; an accidental combination runs ULS checks unchanged; Raami `LoadIDs` adapter maps ids to kinds, `design(load_id)` keeps returning the same scalar utilisation (characterization); `CombinationGenerator` Protocol is satisfied by a stub generator in the test (WP-11 plug-in point). **HUMAN:** none of the combination factors are in code; user-supplied factors are not verified by metku |
| 8d | detection finds the 3-member column and the chord of a Raami truss; does not join at branches or kinks; proposals do not change the model; runs on `tests/raami` truss and frame models |
| 9 | tapered/CF characterization numbers unchanged; shared-code coverage |
| 10-11 | all timber characterization values unchanged; stand-alone `TimberMember` works without a frame; hand-calc cases from public timber tables (strength classes, kmod, kdef) and manufacturer glulam data |
| 13 | matrix row WP-10a updated: status, test names, residual risks |

### 5.1 Acceptance test: simply supported beam, 1 member vs 10-member set

File: `tests/members/test_member_set_equivalence.py` (marker `wp_regression` once green; also part of the WP-10a row of the matrix, which gets the entry "one-vs-ten-member equivalence"). Written **first** in step 8b as a strict xfail; the single-beam half (route A) already runs on the old API and doubles as the characterization baseline.

**Spec.**
- Geometry/material: L = 6000 mm, IPE 300, S355, `code_edition=GEN1`, kind beam, pin at one end (ux, uz fixed), roller at the other (uz fixed), 2D in-plane bending about the strong axis.
- Load: UDL q = 20 N/mm (20 kN/m) as a line load over the full length; analytic reference M_max = qL^2/8 = 90 kNm at midspan, V_max = qL/2 = 60 kN at supports, N = 0 (no axial force; a second variant adds axial compression N = -150 kN to exercise buckling).
- Lateral restraint: restraints only at the two supports (torsion + lateral), so the LTB segment is the full length. For the 10-member route the internal FE nodes carry **no** restraint (checks that an FE node is not a restraint).
- Route A: one beam via the public Raami API (or a `FEMSolver` model through the Protocol when Raami is unavailable), `SteelFrameMember` -> `MemberSet.from_members([m])` (a set of one).
- Route B: the same beam as 10 equal 600 mm members (shared nodes), solved with the same solver and load; `MemberSet.from_members(members_shuffled)` (input order scrambled and two members given with flipped orientation to test ordering/orientation handling), same restraints.

**Compared quantities (A vs B):**
1. actions along the continuous coordinate: M(s), V(s), N(s) at 61 common stations (every 100 mm); max |M|, max |V|, location of max M;
2. cross-section class (flange, web, overall) and the classification record numbers;
3. section resistances N_Rd, M_c,Rd, V_c,Rd and the section utilisations (N, M, V, M+V);
4. buckling and LTB data: design segment list, `L_cr,y`, `L_cr,z`, `L_cr,LT` (auto estimate and used value), M_cr, lambda_LT, chi_LT, chi_y, chi_z;
5. interaction results (6.3.3/6.3.4 utilisations) in the N variant;
6. every `CalculationRecord` of the design: the `result`, `utilisation`, each input/intermediate `value`, `clause`, `formula`, `edition`, `validation_status`; the records are matched by (`check`, `symbol`) and the record lists must have the same keys.

**Tolerances (stated reasoning).**
- A vs B: compared at nodes shared by both discretisations. The beam element is exact for the nodal values under UDL when the solver uses the exact (cubic) Euler-Bernoulli shape functions with consistent equivalent nodal loads, so M and V at nodes agree to floating-point accuracy: **rel 1e-6 (abs 1e-3 N and N*mm floor)**; resistances, classes, Mcr and chi are independent of discretisation and must match to **rel 1e-9** (identical code path). Max M in route B is taken at the node nearest midspan: for 10 elements a node lies exactly at midspan, so max M is exact.
- A/B vs analytic: M_max, V_max compared with qL^2/8 and qL/2 at **rel 1e-6** when the solver is exact for nodal values; if a solver only interpolates linearly between nodes the test documents it and falls back to **rel 1e-3** with a comment (and the test names the solver in the reason). Deflection (SLS variant): A vs B at nodes **rel 1e-6**, against 5qL^4/(384EI) at **rel 1e-6** for the exact element.
- Records: any difference in numbers above is a test failure, not a tolerance change; tolerances are constants at the top of the test file with the reasoning in a comment.

**Variants (short list, each a parametrised case of the same test):**
1. point load P at midspan placed at a node (route B has a node there) vs mid-element for route A (load at member mid-point; for route B at an interior element point) - same results because the set assembles stations at both sides of the jump;
2. point load off-node in route B (inside an element at 0.37 L): the set must give the same M(s) as route A (requires station insertion at load location; checks for smoothing errors);
3. axial compression N = -150 kN with UDL (beam-column check, kyy/kzy, chi, interaction identical);
4. `lcr="auto"` in both routes: the estimated `L_cr` values, method name and provenance text are identical (simply supported => k = 1.0 from the support-table/inflection-point method);
5. user override `L_cr,z = 3000 mm` in both routes: both use 3000 mm, `source="user"`, the record shows the override and the auto estimate, and the numbers equal each other;
6. different profile in half the elements (IPE 300 / IPE 330) is **not** an equivalence case; it belongs to 8b validation tests.

**Output of the test failing.** On mismatch the test prints a compact table (quantity, A, B, rel diff) so differences in modelling (e.g. missing station at a jump) are visible.

**HUMAN sign-off items (never automated, never marked verified by code):** every clause/formula mapping in the new records; Annex A vs B factor tables; Mcr and chi_LT variants; buckling curve selection; classification limits; the timber clauses and kmod/kdef/kc90/k_crit tables; the SLS limit defaults; any change of numbers in 7. Items go on the per-module checklist (WP-20) with source = public example or manufacturer table; status stays `unverified` until a licensed human signs.

## 6. Risks (summary)
1. Timber split (1.3k LOC, weakly tested) - mitigated by characterization first and doing it last.
2. Hidden profile mutation (`profile.Ned/Med`) used by other code (`.MRd` property) - found in step 2.
3. Interaction numerics/behaviour changes (Mz, early return) - isolated commit + human review.
4. Raami and optimizer rely on scalar `design()`/`rmax` - adapter keeps it.
5. History rewrite on the branch - this plan is only a document; code starts after it ends.
6. **Set of members:** (a) estimated buckling lengths can be wrong or unconservative (inflection-point method assumes elastic, frame-independent behaviour; FEM modes may belong to other members) - always labelled estimate, conservative rounding, user override with provenance in records, default behaviour unchanged until opted in; (b) sign/orientation conventions when merging FE member forces; (c) a user may combine members that are not truly one physical member - validation covers geometry only, the responsibility for the combination stays with the user (documented); (d) inconsistent models (different splitting) must give the same results - covered by the equivalence benchmark; (e) Raami/WP-12 coupling through Protocols so `members` stays below `raami`.
7. **Universal facade:** (a) registry/plugin over-generalisation (design too abstract before stainless/concrete exist) - mitigated by registering only steel/timber now and failing clearly for the rest; (b) auto-detected check set could be wrong for unusual sections - visible via `describe_checks`, overridable, clear error otherwise; (c) smart defaults from moment diagrams (including self-weight) can mislead (wrong shape class, destabilising load height assumed) - always estimates with provenance and conservative defaults, user override wins, thresholds human-reviewed; (d) C1/C2/C3 and Cm factor tables are standard-derived: public formulae only, human sign-off; (e) the facade changes the public `design` signature - Raami adapter and optimizer keep a scalar utilisation accessor; (f) self-weight handling must not double count with the user's dead-load case (self-weight case is explicit and flagged).
8. **Load combinations / limit states:** (a) envelope-only input hides simultaneity (N+M interaction can be unconservative or overconservative) - prefer per-combination actions, warn on envelopes; (b) users may forget to include a critical combination - the result lists `combinations_used` and warns when a limit state has no combination; (c) manual superposition is valid only for linear analysis (P-delta/second order combinations must be solved per combination in FEM); (d) mapping Raami integer `LoadIDs` to typed kinds must not break existing `design(load_id)` callers; (e) accidental/fire/seismic enum values exist but are unsupported - the clear error must not suggest they are checked; (f) factors (psi, gamma) stay out of code until WP-11 and human review.
9. **Rev 5 structure/MCP/report:** (a) `metku.design` name is already used by a small legacy package - characterise, replace, no shim; (b) a very wide import move in step 1 (members, joints, rhs_joints) - done as pure `git mv` commits with tests before logic changes; (c) Pydantic models in `design.api` become a public contract - schema snapshots, change only deliberately; internals must not depend on Pydantic; (d) MCP statelessness vs model store - store lives only in the MCP layer, `design()` never reads it; (e) section vs stability split could let users skip stability by accident - `groups` must be explicit, skipped checks always printed in response and report; (f) full reporting (LaTeX, formula catalog, HTML, PDF) is deferred to WP-5, so WP-10a only prints a simplified summary - risk that users expect formulas in the printout; mitigated by the printout stating that records carry `formula`/`clause` and by the optional `include_records`; (g) the printout must stay a thin function of the typed `DesignResponse` so the later report can reuse it without a cycle; (h) `design.structures`/`design.connections` depend on members; raami adapters must stay in raami to avoid cycles; (i) moving CLT slab and removing legacy `design` files change import paths for external users (changelog).
10. Standards policy - no PDFs; public examples only; wording in records is the existing clause strings.

## 7. Open decisions (recommendation first)

1. **Package/rename scope.** Move only member design to `members` now (steel + timber + beam), leaving roof truss, stressed skin, plates, joints, CLT, `truss.py` in `structures` for WP-10c/13? *Recommend yes.*
2. **Check return type.** Always return `MemberCheckResult` (records inside), keeping only the named legacy scalar helpers (`NbRd`, `ncrit`, `slenderness`, `mcrit`, `Cmy`)? *Recommend yes; `check_*` return types change (no shims, CHANGELOG).*
3. **Interaction behaviour fixes.** Fix in WP-10a (Mz term in `check_beamcolumn`, early `[0,0]` return when `My` = 0 though N compression exists) as a separate numeric-changing commit, or keep pinned until WP-20? *Recommend fix, separate commit, flagged for human review.*
4. **Actions input.** Replace the `add_section` dict by `MemberActions` (station dataclass) in this WP, and adapt Raami in the same commit? *Recommend yes; coordinate with WP-12.*
5. **Design-code seam.** Extend `design_codes.py` with `steel_member` and `timber_member` kinds (one registry) rather than a new module? *Recommend extend existing.*
6. **SLS scope.** Member-local deflection only, limits supplied by user/annex (no defaults like L/250 hard-coded)? *Recommend yes.*
7. **Bugs B-list.** Fix `lcr` setter and `Raami.add` rejecting `MultiSpanSteelMember` inside WP-10a, or leave to WP-12? *Recommend WP-12 (they are Raami bugs), unless step 1 touches them.*
8. **Timber depth.** Records for all existing timber checks (step 11) now, or only strengths + the main section/stability checks and leave tapered/apex checks without records until later? *Recommend main checks now, tapered/apex records later (human review burden).*
9. **Tapered/CF members.** Rebuild on shared checks (step 9) in this WP, or leave legacy classes moved but unchanged? *Recommend rebuild; defer only if numbers diverge.*
10. **Python naming.** Rename Eurocode-unrelated Finnish names (`kaava6_55`, `alfa`, `lamda`) and PEP 8 camel names (`NbRd`) now? *Recommend keep Eurocode symbols (`N_b_Rd` style only where standard-like), rename Finnish non-standard names; aliases only for the characterization-pinned ones.*
11. **gen2.** Provide only the Protocol hook, no gen2 member checks in this WP? *Recommend yes (WP-24).*

Added after user feedback (set of members):

12. **Set of members in WP-10a.** Include `MemberSet` (manual combination, validation, continuous coordinate, segments) as part of WP-10a (steps 8a-8d), steel first, timber later? *Recommend yes, steel only; timber sets after step 11.*
13. **Auto buckling lengths default.** Estimator off by default (`lcr` default stays `[1.0, 1.0]`, `source="default"`) and opt-in `lcr="auto"`, or on by default for sets? *Recommend opt-in for single members, on by default for multi-member sets where the user gets the estimate shown; characterization numbers stay unchanged either way.*
14. **Estimator methods.** Ship the support-table fallback and inflection-point method in 1.0, and the FEM critical-load path only when the WP-7 buckling result is available (guarded)? *Recommend yes; sway indication is a flag, not an automatic switch of the design method.*
15. **Provenance in records.** Keep the `CalculationRecord` schema unchanged and write auto/user provenance into input descriptions and `notes` now, or add a `source` field to `CalcInput` (schema change, JSON round-trip tests)? *Recommend description/notes now; add the field with WP-20 if reviewers want it machine-readable.*
16. **Automatic detection.** Proposals only (never applied silently), with the tolerances (default 1 deg, 1 mm) user-configurable? *Recommend yes.*

Added after the "universal member design" goal:

17. **Facade shape.** `design(member_or_set, actions, ...)` as a function over a `Designable` Protocol, with `SteelMember.design()`/`TimberMember.design()` as thin wrappers? *Recommend yes.*
18. **Registry.** Check sets selected by a `CheckSetRegistry` keyed on (material family, section family, edition) with a `Check` plugin Protocol, built on `design_codes`; entry-point discovery later? *Recommend in-process registry now, entry points deferred.*
19. **Unsupported materials.** Stainless, concrete, composite registered as "unsupported" with a clear `UnsupportedMemberError` until their code exists (stainless EN 1993-1-4 only if the module is present)? *Recommend yes; no fallback to carbon-steel checks.*
20. **Self-weight.** Include self-weight as an explicit, flagged load case for estimating moment shape and load height when no other action is given, never added to the design actions automatically (no double counting)? *Recommend yes.*
21. **C1/C2/C3 and Cm source.** Standard moment diagrams via closed-form/tabulated public values plus a documented general-diagram fallback, all marked estimate and subject to human review of tables; old defaults (`[1.12, 0.45, 0.525]`, Cmy 0.9) remain the source="default" fallback? *Recommend yes.*
22. **Modernisation vs numbers.** Replace mutable state and list parameters with frozen dataclasses/`Parameter`/pure functions (Pydantic only at the JSON boundary), keeping the pinned characterization numbers as the contract? *Recommend yes.*
23. **Lcr default in the facade.** In the universal facade, estimates are on by default for sets and for beams with LTB, off (old `[1.0, 1.0]`) for single legacy members unless `lcr="auto"`; every run lists the used values? *Recommend yes (refines decision 13).*
24. **Concrete/composite/fire.** Fire parts only as optional check sets when WP-19 delivers them, concrete and composite entirely deferred (registered stubs)? *Recommend yes.*

Added after the load-combination questions:

25. **Typed limit states.** Add `LimitState`/`CombinationKind` and a `CombinationRef` on every combination (replacing the integer-encoded meaning only inside `members`; Raami keeps its ids via an adapter)? *Recommend yes.*
26. **Default selection.** `design()` defaults to all combinations of the requested limit state, with explicit selection filters (names, kinds, tags, include/exclude) and a result listing combinations used? *Recommend yes; explicit over implicit.*
27. **Governing reporting.** Return per-combination records plus a governing combination per check and overall? *Recommend yes.*
28. **Envelope input.** Accept envelopes only with a warning record (no governing-combination info, interaction conservative), per-combination actions being the recommended path? *Recommend allow with warning.*
29. **Manual combinations before WP-11.** Provide a small `ManualCombination` helper (linear superposition of per-load-case actions, user-supplied factors) plus Raami `LoadCombination` as the path for non-linear cases? *Recommend yes; no factors in code.*
30. **WP-11 interface.** Define the `CombinationGenerator` Protocol now (no implementation), generated combinations editable with `source` recorded? *Recommend yes.*
31. **Deferred limit states.** **DECIDED (user): accidental (ACC) combinations are checked like ULS with the ordinary ULS checks.** Fire and seismic remain hooks that raise a clear unsupported error.
32. **SLS limits.** SLS deflection limits and the SLS combination kind used are user/annex inputs with no defaults? *Recommend yes (refines decision 6).*

Rev 5 decisions (user input on module structure, MCP, section/member split, MemberSet, request, report). Items 33, 35-37 follow user statements and are recorded as **DECIDED (user)** unless marked otherwise; the rest need confirmation:

33. **Package structure.** **DECIDED (user):** `metku.design.members.steel` (+ `.timber` later), `metku.design.structures.truss` (+ other structure-level design), `metku.design.connections`; supersedes decision 1 and the `members`/`joints` names of 03-plan section E; `metku.joints` is never created; `metku.structures` removed after WP-13. Layers and import-linter contracts as in 3.11.
34. **Legacy and stray modules. DECIDED (user, yes to all three):** (a) legacy `metku.design.{cross_section,steel_section}` replaced by `design.sections` and deleted after a characterization test (no shim); (b) `clt_slab` moves to `metku.sections.timber`; (c) `design.sections` is the section-design module name.
35. **MCP-first.** **DECIDED (user):** Pydantic-serialisable stateless requests/responses, explicit names/ids, JSON and text/Markdown results, schema snapshot per public model, MCP tools as thin wrappers (sketch in 3.12). Open detail: should `DesignRequest` always embed members and actions (self-contained), with a model store only in the MCP layer? *Recommend yes.*
36. **Section vs member design split.** **DECIDED (user):** separate modules (`design.sections` vs `design.members.*.stability`), explicit `groups`, skipped checks reported. Open detail: allow stability-only runs (section resistances computed internally, not reported)? *Recommend yes.*
37. **Stability parameters and MemberSet rule.** **DECIDED (user):** all stability parameters user-definable and reported with provenance; MemberSet only from connected and continuous members.
38. **MemberSet details (supersedes 16).** (a) No `max_kink`/unconnected mode; numerical tolerances only (angle default 1 deg, position 1 mm, configurable in the request but not a mode); (b) automatic detection returns proposals only and obeys the same rules? *Recommend yes.*
39. **Releases at internal nodes. DECIDED (user, yes):** a hinge/release between parts breaks continuity -> `MemberSetError(release_at_node)`; the parts are designed as separate members.
40. **Report formulas. DEFERRED (user):** LaTeX formula catalog and `formula_latex` are not part of WP-10a; reporting is its own topic (WP-5). `CalculationRecord` stays unchanged.
41. **Report location and formats. DEFERRED (user)** with 40; WP-10a delivers only the simplified text/Markdown printout `metku.design.report.print_design` (3.16).
42. **DesignRequest defaults.** No hidden defaults for `checks.groups`, `combinations` (except "all of the requested limit state") and deflection limits; the API requires them explicitly? *Recommend yes (explicit over implicit; refines 6, 26, 32).*
43. **Unit suffixes at the API.** Boundary uses explicit unit suffixes (`_mm`, `_kN`, `_kNm`, `_MPa`) as the current MCP server, converted once in `design.api`; pint quantities accepted only in the Python facade? *Recommend yes.*

Numbering note (latest, rev 6): decisions 1-11 unchanged except 1 superseded by 33; 12-16 set of members (16 superseded by 38); 17-24 universal design; 25-32 combinations (31 decided); 33-43 module structure, MCP, section/member split, MemberSet rules, request, report (34, 39 decided; 40, 41 deferred). Work breakdown changes: step 1 redefined (design package + migration), step 4 = section design module, new 8h (API), 8i (simplified printout), 8j (MCP).

## Open decisions, one-go approval list (rev 6)

Already decided by the user: 31 (ACC like ULS), 33 (package structure), 34 (yes x3), 35/36/37 (user parts), 39 (release breaks continuity); deferred: 40, 41 (reporting is WP-5). **Approving this list as a whole means accepting every recommendation below.** Items marked (!) are the ones with the largest consequences and deserve a deliberate yes/no.

| # | Decision | Recommendation |
|---|---|---|
| 2/17 (!) | `check_*`/`design()` return result objects with records; `design()` a single facade function over a `Designable` Protocol, class methods thin wrappers; legacy scalar helpers (`NbRd`, `ncrit`, `slenderness`, `mcrit`, `Cmy`) kept | yes |
| 3 (!) | Fix interaction bugs (missing Mz term, early `[0,0]` return) in a separate numeric-changing commit with human review | yes |
| 4 (!) | Replace `add_section` dict with `MemberActions`; Raami adapted in the same commit | yes |
| 5, 18 | Extend `design_codes.py` with steel/timber member kinds; in-process `CheckSetRegistry` now, entry points later | yes |
| 6, 32, 42 | SLS deflection limits and SLS kind are user inputs, no hidden defaults; `checks.groups`, combinations and limits explicit in the request | yes |
| 7 | `lcr` setter and `Raami.add` MultiSpan bugs are fixed in WP-12 | yes |
| 8 | Timber records for the main checks now, tapered/apex checks later | yes |
| 9 | Rebuild tapered and cold-formed members on shared checks | yes (defer only if numbers diverge) |
| 10 | Rename Finnish non-standard names; keep Eurocode symbols; aliases only for pinned names | yes |
| 11, 24 | gen2 only as Protocol hook; fire/concrete/composite as unsupported stubs | yes |
| 12 (!) | Include `MemberSet` (steel only) in WP-10a (steps 8a-8d) | yes |
| 13/23 (!) | Automatic buckling lengths opt-in for single legacy members, on by default (shown, overridable) for sets and LTB beams | yes |
| 14 | FEM critical-load estimate guarded until WP-7 buckling result exists; sway indication is a flag, not an automatic design-method switch | yes |
| 15 | Provenance in record `notes`/input descriptions; no schema change | yes |
| 16 -> 38 | MemberSet: numerical tolerances only (angle 1 deg, 1 mm), detection proposes only, same rules | yes |
| 19 | Stainless/concrete/composite raise `UnsupportedMemberError` with clear message | yes |
| 20 | Self-weight is an explicit flagged load case for shape/load-height estimates only, never added to actions | yes |
| 21 (!) | C1-C3 and Cm factors from public closed forms/tabulated values with a general-diagram fallback, all marked estimate and human-reviewed; old defaults stay as fallback | yes |
| 22 | Frozen dataclasses/`Parameter`/pure functions; Pydantic only at the JSON boundary; characterization numbers are the contract | yes |
| 25-27 | Typed `LimitState`/`CombinationKind`/`CombinationRef`; default selection = all combinations of the limit state with filters; governing combination per check | yes |
| 28 | Envelope-only input allowed with a warning record | yes |
| 29, 30 | `ManualCombination` helper (linear superposition, user factors) before WP-11; `CombinationGenerator` Protocol defined now | yes |
| 35 detail | `DesignRequest` embeds members and actions (self-contained); model store only in the MCP layer | yes |
| 36 detail | Stability-only runs allowed (section resistances computed internally, not reported) | yes |
| 43 | API boundary uses explicit unit suffixes (`_mm`, `_kN`, `_kNm`, `_MPa`); pint only in the Python facade | yes |

Not decision items but to be aware of: the WP-10a printout (3.16) is deliberately minimal; the full report with LaTeX formulas is a later WP-5 topic; the 1-beam vs 10-beam test (5.1) is the first test of the MemberSet step.

Numbering note (previous): decisions 1-11 unchanged; 12-16 set of members; 17-24 universal design; 25-32 load combinations and limit states. Work breakdown additions: 3b, 8e, 8f, 8g. Work breakdown steps 8a-8d were inserted (no renumbering of 0-13).
