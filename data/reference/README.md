# ANI reference genomes

`ani_reference_genomes.tsv` lists the 18 genomes against which every study
genome's average nucleotide identity was computed in stage 21:

- **16 *Enterobacter* genomes** - one reference or type-strain genome per
  named species of the complex and its close relatives; 12 of these 16 are
  type strains. The four that are not are *E. cloacae*, *E. cloacae* subsp.
  *cloacae*, *E. cloacae* subsp. *dissolvens* and *E. bugandensis*.
- **2 outgroups** - *Klebsiella pneumoniae* HS11286 and *Escherichia coli*
  K-12 MG1655, both type strains, included so that the ANI scale carries
  values well below the species boundary.

14 of the 18 are type strains in total.

Each row gives the accession, assembly name, NCBI organism name, RefSeq
category, assembly level, whether it is a type strain, its role, and a
`datasets` command that retrieves it.

The sequences themselves are not redistributed. Stage 21 fetches them once
through the NCBI Datasets API and caches them under
`$ECC_DATA_ROOT/reference_genomes/`.

## The limitation this panel imposes

One genome per named species is the minimum that makes an assignment
possible, and it is also the main limitation of the taxonomic result. Ten of
the 148 study genomes fall below 95% ANI to *every* reference here, their
nearest relatives being *E. asburiae* (eight) and *E. quasihormaechei* (two).
Those genomes are reported as unassigned at the threshold, not as lying
outside the complex: the most economical explanation is that the panel
contains no sufficiently close representative.

Within the complex, assignment is not resolvable at this precision at all.
The median margin between the best and second-best matching reference is 0.07
percentage points, and 112 of 148 genomes lie within one percentage point of
a second species. The per-genome values are in
`../../tables/supplementary/S26_ani_reference_assignment.csv` and the full
matrix in `S27_ani_reference_matrix.csv`.
