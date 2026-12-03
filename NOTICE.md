# Third-party data and terms

The [MIT Licence](LICENSE) covers the contents of this repository: the
analysis code, the documentation, and the derived result tables and figures.

It does **not** extend to third-party data. This repository does not
redistribute any of the following; each is retrieved from its source and
remains subject to its own terms.

| Data | Source | Terms |
|---|---|---|
| Genome assemblies, proteomes and annotations of the 148 analysed genomes | NCBI RefSeq | [NCBI data usage policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) |
| 18 reference and type-strain genomes used for the ANI comparison | NCBI | [NCBI data usage policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) |
| Pfam profile hidden Markov models | InterPro / Pfam, EMBL-EBI | [InterPro terms of use](https://www.ebi.ac.uk/interpro/) |

Accessions and retrieval commands are in
[`config/genome_accessions.tsv`](config/genome_accessions.tsv),
[`data/metadata/sample_manifest.tsv`](data/metadata/sample_manifest.tsv) and
[`data/reference/ani_reference_genomes.tsv`](data/reference/ani_reference_genomes.tsv).
The Pfam accessions used are listed in
[`config/analysis_parameters.yaml`](config/analysis_parameters.yaml).

No sequencing was performed for this study and no new sequence data were
generated. The derived tables, matrices and figures in this repository are
original work under the repository licence.
