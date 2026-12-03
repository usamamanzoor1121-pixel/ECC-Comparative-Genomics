#!/usr/bin/env python3
"""Stage 0 - record the computational environment and the pan-genome settings.

Writes a manifest of the Python interpreter, the installed library versions
and the external tools used, and recovers the parameters of the pan-genome
run - clustering identity and coverage, clustering mode, partitioning
settings and random seed - from the metadata stored inside pangenome.h5, so
that every later stage can be attributed to a recorded configuration.

Inputs (read-only):
  $ECC_DATA_ROOT/output/pangenome/ppanggolin_148_results/pangenome.h5
Outputs:
  config/software_versions.tsv
  results/pan_genome/ppanggolin_parameters.json
"""
from __future__ import annotations
import importlib
import json
import pickle
import platform
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]          # repository root
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _paths import CONFIG, DATA, result                     # noqa: E402

H5 = DATA / "output/pangenome/ppanggolin_148_results/pangenome.h5"

MODULES = ["numpy", "pandas", "scipy", "sklearn", "statsmodels", "matplotlib",
           "h5py", "tables", "Bio", "dendropy", "pyfamsa", "networkx", "docx",
           "veryfasttree", "seaborn"]


def software_table() -> list[tuple[str, str, str]]:
    rows = [("python", platform.python_version(), sys.executable),
            ("platform", platform.platform(), "")]
    for m in MODULES:
        try:
            mod = importlib.import_module(m)
            v = getattr(mod, "__version__", "unknown")
            rows.append((m, str(v), getattr(mod, "__file__", "") or ""))
        except Exception as exc:                      # module absent
            rows.append((m, f"NOT_AVAILABLE ({type(exc).__name__})", ""))
    return rows


def external_tools() -> list[tuple[str, str, str]]:
    """Tools invoked as programs rather than imported. Versions are read back
    from the result files the runs themselves wrote, so the table records
    what actually ran and not what happens to be installed now."""
    import json as _json
    rows: list[tuple[str, str, str]] = []
    sweep = result("threshold_sweep.json")
    if sweep.exists():
        prov = _json.loads(sweep.read_text(encoding="utf-8")).get(
            "provenance", {})
        if prov.get("ppanggolin_version"):
            rows.append(("ppanggolin", prov["ppanggolin_version"],
                         "invoked under WSL by "
                         "20_clustering_threshold_sweep.sh"))
        if prov.get("mmseqs_version"):
            rows.append(("mmseqs2", prov["mmseqs_version"],
                         "bundled with ppanggolin; build hash recorded by "
                         "20_clustering_threshold_sweep.sh"))
    ani = result("ani_taxonomy.json")
    if ani.exists():
        est = _json.loads(ani.read_text(encoding="utf-8")).get(
            "method", {}).get("estimator", "")
        if "sourmash" in est:
            v = est.split("sourmash", 1)[1].split(")", 1)[0].strip()
            rows.append(("sourmash", v or "unknown",
                         "invoked by 21_ani_taxonomy.py"))
        rows.append(("NCBI Datasets API", "v2alpha",
                     "queried by 21_ani_taxonomy.py"))
    return rows


def ppanggolin_params() -> dict:
    """PPanGGOLiN stores its run parameters as a pickled dict in an HDF5
    attribute. Decode it rather than relying on a transcribed value."""
    if not H5.exists():
        return {"error": f"missing {H5}"}
    import h5py
    out: dict = {}
    with h5py.File(H5, "r") as f:
        st, info = f["status"].attrs, f["info"].attrs
        out["status"] = {k: (v.decode() if isinstance(v, bytes) else
                             (int(v) if hasattr(v, "item") else v))
                         for k, v in st.items() if k not in ("CLASS", "TITLE", "VERSION", "FILTERS")}
        for k in ("numberOfClusters", "numberOfGenes", "numberOfGenomes",
                  "numberOfPersistent", "numberOfShell", "numberOfCloud",
                  "numberOfPartitions", "numberOfEdges"):
            if k in info:
                out[k] = int(info[k])
        for k in ("parameters", "persistentStats", "shellStats", "cloudStats",
                  "numberOfSubpartitions"):
            if k in info:
                raw = info[k]
                raw = raw.tobytes() if hasattr(raw, "tobytes") else raw
                try:
                    out[k] = pickle.loads(raw)
                except Exception as exc:
                    out[k] = f"UNPICKLE_FAILED: {exc}"
    # Counter objects are not JSON-serialisable
    if isinstance(out.get("numberOfSubpartitions"), dict) is False and \
            hasattr(out.get("numberOfSubpartitions"), "items"):
        out["numberOfSubpartitions"] = dict(out["numberOfSubpartitions"])
    return out


def main() -> None:
    rows = software_table() + external_tools()
    tsv = CONFIG / "software_versions.tsv"
    with tsv.open("w", encoding="utf-8") as fh:
        fh.write("component\tversion\tlocation\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    print(f"[00] wrote {tsv}")
    for r in rows:
        print(f"    {r[0]:<14} {r[1]}")

    par = ppanggolin_params()
    jp = result("ppanggolin_parameters.json")
    jp.write_text(json.dumps(par, indent=2, default=str), encoding="utf-8")
    print(f"[00] wrote {jp}")
    print(json.dumps(par, indent=2, default=str))


if __name__ == "__main__":
    main()
