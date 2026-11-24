# Disclaimer

metku is provided under the MIT licence **without warranty of any kind**.

!!! danger "Results must be verified by a qualified engineer"
    Calculation results, utilization ratios and generated reports are aids, not certified design.
    Every result used for a real structure **must be checked by a qualified structural engineer**
    who takes responsibility for the design.

## Editions and national annex are explicit

- The library never assumes a Eurocode edition. You choose `gen1` or `gen2` explicitly; the two
  generations are not interchangeable. See [Eurocode editions](concepts/eurocode-editions.md).
- National parameters come from an explicit national annex object (Finland for 1.0). Results are only
  valid for the edition and annex recorded with them.
- metku does not reproduce the text of the standards. You need your own licensed copy to interpret
  clause references.

## Validation status

Each design module carries a validation status (`unverified`, or `verified` with source, edition,
reviewer and date). Only a human reviewer can mark a module verified. Treat anything
`unverified` as untested against the standard. See
[Verification and validation](concepts/verification.md).

## Pre-1.0

Until v1.0.0 the software is under active refactoring; behaviour may change without notice.
