# Numeric record fixtures

These fixed, data-only records exercise state, representation, time-method and
accepted-step history imports. Read them with `mdemat.utils.io.readRecord`.
`provenance.json` records each file digest.

The record `schemaVersion` describes the storage grammar and is independent of
the toolbox release. Import tests preserve schema-1 records and independently
check mathematical values and continued BDF and splitting trajectories.

Do not regenerate numerical payloads with the implementation under test.
Toolbox producer labels are metadata; changing a label must preserve every
numeric MAT element and the record schema.
