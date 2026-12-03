# Tests

Four test modules, run with pytest from the repository root:

```bash
python -m pytest tests/ -v
```

They need no genome data, no network access and no external tools: every
input they read is committed. That is the point of them - they check the
repository as published.

Their own dependencies are in [`../requirements-dev.txt`](../requirements-dev.txt)
and are separate from the analysis dependencies. Two checks degrade rather
than fail if an optional package is missing: the YAML parsing tests skip
without `pyyaml`, and the CITATION.cff schema validation skips without
`jsonschema` and `cffconvert`.

| Module | What it checks |
|---|---|
| `test_input_files.py` | that every file the documentation and the scripts refer to exists, that the configuration parses, and that the committed tables and matrices have the expected shape, columns and value domains |
| `test_data_integrity.py` | internal consistency of the committed data: that the partition counts sum to the family total, that the presence matrices carry only 0 and 1 over exactly the 148 analysed genomes, that the accession lists agree with one another, and that the trees carry 148 tips |
| `test_result_consistency.py` | that the headline numbers quoted in `README.md` and `docs/` match the result files they are quoted from, and that derived quantities agree between the files that report them |
| `test_audit_corrections.py` | the specific defects the pre-release audit found, so that none can silently regress: the srfABC genome counts and intergenic distances re-derived from the coordinate table, the absence of independence claims about the six analytical frameworks, CITATION.cff validity against the CFF 1.2.0 schema, agreement between the Jaccard row labels that stage 11 writes and the figure script reads, the reproducibility claims matching what was measured, and the reference-panel type-strain attribution |

A failure in `test_result_consistency.py` means the documentation and the
results have diverged. The result files are the authority; the prose is what
needs correcting.
