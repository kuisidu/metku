# Eurocode editions and national annex

## Generations

metku implements two generations of the Eurocodes as separate packages:

| Package | Meaning | Status |
|---|---|---|
| `metku.eurocodes.gen1` | first generation (2002–2006 editions, incl. corrigenda) | to be complete and stable first |
| `metku.eurocodes.gen2` | second generation (2022 and later) | incremental, part by part |
| `metku.eurocodes.common` | edition identifiers, national annex type, protocols, registry | shared |

The generations are **not interchangeable**. The library never assumes an edition: callers always
name it explicitly (a `code_edition` is required wherever a check is configured), and mixing editions
raises an `EditionMismatchError`.

```python
from metku.eurocodes.common.edition import EurocodeGen

EurocodeGen.GEN1
EurocodeGen.GEN2
```

## National annex

National parameters (NDPs) are carried by explicit `NationalAnnex` objects rather than global
settings. Finland (FI) is the only annex planned for 1.0. Results record the edition and the annex
they were computed with.

## Calculation records

Checks return calculation records (quantity, formula, clause reference, inputs, intermediate values,
result, utilization, edition, annex and [validation status](verification.md)).

See the [API reference](../reference/eurocodes.md) for the shared edition types.
