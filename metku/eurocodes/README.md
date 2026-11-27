# metku.eurocodes

Two generations of the Eurocodes live side by side. They are **not interchangeable**, so the
edition is always explicit - there is no default and nothing is re-exported from
`metku.eurocodes`.

```
metku/eurocodes/
  common/    EurocodeGen, EditionMismatchError, require_same_edition, get_code (registry),
             EN1993Part1_1 Protocol, NationalAnnex dataclass
  gen1/      first generation (EN 199x editions of 2002-2006, e.g. EN 1993-1-1:2005+AC:2006)
    en1991 ... en1995, national_annex.py (FI)
  gen2/      second generation (2022 editions) - SKELETON, stubs only, IMPLEMENTED = False
```

## Rules

1. **Edition must be explicit.** Design objects take a required keyword `code_edition: EurocodeGen`
   (`SteelMember`, `CFSteelMember`, `WebTaperedSteelMember`, `TimberMember`, `EndPlateJoint`,
   `FinPlateJoint`, `ColumnBase`). Gen1-only classes (`SteelSection` family, `TimberSection`,
   `RHSJoint` family) declare `code_edition = EurocodeGen.GEN1` as a class attribute.
2. **No implicit imports of a generation** from edition-agnostic code. Resolve modules with
   `get_code(edition, "en1993-1-1")`; it raises `NotImplementedError` for gen2 skeleton parts.
3. **Mixing generations raises** `EditionMismatchError` (`require_same_edition`), e.g. a gen2
   member with a gen1 profile.
4. Every generation's `en1993_1_1` must satisfy `common.protocols.EN1993Part1_1`.
5. Nationally determined parameters come from a `NationalAnnex` per edition and country
   (`gen1/national_annex.py: FI`); the `constants.py` modules read from it.

## Adding a gen2 part

1. Create/replace the stub in `gen2/<enXXXX>/<enXXXX_p_p>.py` with the same public names and
   signatures as the gen1 module (for EN 1993-1-1: the `EN1993Part1_1` Protocol).
2. Implement the rules from the standard text you are licensed to use (never from AI-mined
   standards PDFs); cite the clause in each docstring; set `IMPLEMENTED = True`.
3. Register the part in `common/registry.py` (`_PARTS`) if it is new.
4. Add gen2 values to `gen2/national_annex.py` (`NATIONAL_ANNEXES`).
5. Add tests; a human must mark the module verified.

## National Annex TODO (not yet moved into `NationalAnnex`)

| Where | Value | Note |
|---|---|---|
| `gen1/en1995/en1995_1_1.py` | `kmod_data`, `kdef_data` tables | verified for sawn/glulam/LVL (see status table); kept as module tables |
| `gen1/en1993/en1993_1_8/en1993_1_8.py` (~l.79) | correlation factor beta_w per steel grade | table value of the standard, not an NDP |
| `gen1/en1993/en1993_1_1.py` | `sway_imperfection` phi0 = 1/200 | check NDP status |
| `gen1/en1993/en1993_1_1.py` | `buckling_curve` imperfection factors | standard values, not NDP |

## FI National Annex value status (`gen1/national_annex.py`)

Source "TR2019" = Finnish NA, Ter?srakenteet 2019 (consulted by a human; not read by AI tooling).

| Value | Status | Note |
|---|---|---|
| gammaM0 = 1.0, gammaM1 = 1.0, gammaM2 = 1.25 | verified (TR2019) | gammaM1 = 1.0 is conditional on buckling curves per NA 6.3.4(1)/Table 2 (S460 rolled I: z-z curve a instead of a0 / b instead of a); that curve rule is **not implemented** |
| gammaM2 = 1.25 for welds | verified, condition | weld quality class >= C (EN ISO 5817), no open pipe cavity; recorded as `weld_quality_class_min`, not enforced |
| gammaM2_accidental = 1.1 | verified (TR2019) | accidental (non-fire) situations; not used by code yet |
| lambda_LT0, beta_LT (rolled 0.4/0.75, welded 0.2/1.0), f_kc = 1.0 | verified (TR2019) 6.3.2.3 | recorded only. `SteelMember.LT_buckling_strength` hard-codes 0.4/0.75 ("specific") and 0.2/1.0 ("general"); the "general" method there is not the same as NA "welded", so it was **not wired** (TODO: decide mapping, add LTB curve per NA Table 1) |
| preload_factor = 0.7 | verified (TR2019) 1993-1-8 3.4.2(1) | not used by code yet |
| gammaMfi = 1.0 | **unverified** | fire factor; not confirmed in TR2019; 1993-1-9 NA gives no numeric gammaMf |
| gammaM5 = 1.0 | **unverified** | not in TR2019 |
| gammaC, gammaS, alpha_cc, gammaV | **unverified** | not in TR2019 |
| gammaM_st 1.3, gammaM_glt 1.25, gammaM_lvl 1.2, gammaM_other 1.3 | verified (EK5L2020) | Table 2.7; other = other particleboard/fibreboards |
| gammaM_connections 1.3, gammaM_accidental_timber 1.0, gammaM_fi_timber 1.0 | verified (EK5L2020) | not used by code yet |
| k_m = 0.7 (rectangular sawn/glulam/LVL), k_m_other = 1.0 | verified (EK5L2020) | `TimberMember` uses 0.7 only; all current timber sections are rectangular, so the 1.0 case is not needed yet |
| kmod perm/mt/inst, kdef (sawn, glulam, LVL) | verified (EK5L2020) Tables 3.1, 3.2 | kmod 'lt' and 'st' entries are not in that guide: **unverified**. Panel-product kmod/kdef rows not implemented (medium hard fibreboard row ambiguous: verify first) |

Source "EK5L2020" = Eurokoodi 5 lyhennetty suunnitteluohje 2020 (Puuinfo), consulted by a human.

### Timber strength class cross-check (`metku/materials/timber_data.py` vs EK5L2020 Table 3.3)

The repo tables follow older editions (EN 338:2003 / EN 14080:2005). Fixed: C24 `fvk` 2.5 -> 4.0.
Differences listed for the user, **not changed** (repo -> guide):

| Class | Differences |
|---|---|
| C18 | ft0k 11 -> 10; ft90k 0.5 -> 0.4; fvk 2.0 -> 3.4 |
| C24 | ft0k 14 -> 14.5; ft90k 0.5 -> 0.4 |
| C30 | ft0k 18 -> 19; ft90k 0.6 -> 0.4; fc0k 23 -> 24; fvk 3.0 -> 4.0 |
| GL24c | ft0k 14 -> 17; ft90k 0.35 -> 0.5; fc0k 21 -> 21.5; fc90k 2.4 -> 2.5; fvk 2.2 -> 3.5; E0mean 11600 -> 11000; rhok 350 -> 365 |
| GL30c | ft0k 20 -> 19.5; fc0k 25 -> 24.5; fc90k 3.0 -> 2.5 |
| GL30cs | not in repo (28/18.7/0.5/23.3/3.0/3.5, E0 12500) |

The strength-class tables should be moved to the current edition as a whole rather than patched per value.

Other TR2019 notes (not parameters in code): 1993-1-8 recommends bolt classes 8.8 and 10.9 only;
1993-1-5 5.1(2) note 2 uses recommended eta for steel temperature <= 400 C and eta = 1.00 above.
