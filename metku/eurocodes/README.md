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
| `gen1/en1995/en1995_1_1.py` | `kmod_data`, `kdef_data` tables | clear NDP-style tables; move when annex source is at hand |
| `gen1/en1993/en1993_1_8/en1993_1_8.py` (~l.79) | correlation factor beta_w per steel grade | table value of the standard, not an NDP |
| `gen1/en1993/en1993_1_1.py` | `sway_imperfection` phi0 = 1/200 | check NDP status |
| `gen1/en1993/en1993_1_1.py` | `buckling_curve` imperfection factors | standard values, not NDP |
| `gen1/national_annex.py` FI | all values | **need human verification against the Finnish annex** |
