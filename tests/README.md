# Tests

Three test modules, run with pytest from the repository root:

```bash
python -m pytest tests/ -v
```

They need no genome data, no network access and no external tools: every
input they read is committed. That is the point of them - they check the
repository as published.

| Module | What it checks |
|---|---|
| `test_input_files.py` | that every file the documentation and the scripts refer to exists, that the configuration parses, and that the committed tables and matrices have the expected shape, columns and value domains |
| `test_data_integrity.py` | internal consistency of the committed data: that the partition counts sum to the family total, that the presence matrices carry only 0 and 1 over exactly the 148 analysed genomes, that the accession lists agree with one another, and that the trees carry 148 tips |
| `test_result_consistency.py` | that the headline numbers quoted in `README.md` and `docs/` match the result files they are quoted from, and that derived quantities agree between the files that report them |

A failure in `test_result_consistency.py` means the documentation and the
results have diverged. The result files are the authority; the prose is what
needs correcting.
