# Units policy

!!! note "Planned"
    The unit layer (`metku.units`) is under development; the choice between an existing units package
    and a thin in-house layer is still open.

- Users can choose units for modelling and for reading results.
- Conversion happens **only at the public API boundary**.
- Internally all calculations use plain floats in one fixed unit system, so hot loops stay fast
  (NumPy arrays and floats).
- Public models and results are Pydantic v2 models that serialise to JSON/dict and embed the metku
  version, the Eurocode edition and the national annex.
- Inputs are validated at construction, with clear error messages.
- Eurocode symbols (`N_Ed`, `fy`, `gammaM0`) are used where they match the standard; PEP 8 names elsewhere.
