# NCBI taxids of the references of SILVA and UNITE

Gives each reference of SILVA or UNITE an NCBI taxid by the
classification curated by the database, so its hits vote in
[`blast_lca()`](https://heronoh.github.io/BLASTr/reference/blast_lca.md)
like those of the NCBI databases. Used by
[`make_silva_db()`](https://heronoh.github.io/BLASTr/reference/reference_dbs.md)
and
[`make_unite_db()`](https://heronoh.github.io/BLASTr/reference/reference_dbs.md);
also useful to build these databases another way (give the result to
[`make_blast_db()`](https://heronoh.github.io/BLASTr/reference/make_blast_db.md)
as `taxid_map`).

## Usage

``` r
reference_taxids(
  headers,
  db = c("SILVA", "UNITE"),
  silva_taxonomy = NULL,
  taxonomy_db = NULL
)
```

## Arguments

- headers:

  FASTA headers of the database (with or without `">"`), in the format
  of the SILVA SSU Ref NR99 FASTA
  (`"<accession>.<start>.<end> <path;...;organism>"`) or of the UNITE
  general FASTA release
  (`"<name>|<accession>|<SH>|<type>|k__...;s__..."`).

- db:

  `"SILVA"` or `"UNITE"`.

- silva_taxonomy:

  SILVA: the taxonomy file of the release (`tax_slv_ssu_<release>.txt`,
  plain or gzipped, in `Exports/taxonomy/` of the SILVA site), which
  gives the rank of each level of the paths; or a data frame with its
  columns `path`, `taxid` and `rank`.

- taxonomy_db:

  NCBI taxonomy database (see
  [`get_tax()`](https://heronoh.github.io/BLASTr/reference/get_tax.md));
  `NULL` uses the current one. Use the one of the searches, so the
  taxids exist there.

## Value

A tibble with one row per header, in the same order: `subject` (the id
of the header), `ncbi_taxid`, `ncbi_name` and `ncbi_rank` (`NA` when
unmapped), `rule`, `matched_name` (the name the taxid was found by),
`source_name` (SILVA: the organism of the record; UNITE: the species
name) and `domain`.

## Details

**SILVA.** The SILVA path is curated down to the genus; the last name of
the header is the organism of the original record, which SILVA does not
curate (sometimes the host or the environment, often "uncultured
bacterium"). The taxid is, in this order:

- the NCBI species, when the organism is a species of the genus of the
  path (`rule` `"species"`);

- for chloroplasts and mitochondria, the organism of the record, the
  owner of the organelle (`"organelle_species"`, `"organelle_genus"`);

- the organism of the record, when it is a species with a formal name
  inside the clade of the path and, when the path has a genus, of that
  genus in the NCBI (genera renamed in the NCBI); a path without a genus
  only counts this way for eukaryotes, whose SILVA path stops above the
  genus in animals and plants (`"organism_in_path"`);

- otherwise the deepest name of the path that exists in the NCBI
  (`"silva_path"`): names that are not taxa ("uncultured", "Incertae
  Sedis") are skipped, and genera joined by SILVA
  ("Escherichia-Shigella") go to the common ancestor of the parts
  (`"silva_path_lca"`).

So a reference named "uncultured bacterium" whose SILVA path reaches
*Pseudomonas* gets the taxid of *Pseudomonas*.

**UNITE.** The UNITE classification is curated: the NCBI species when
the species has a formal name ("Genus epithet" of the genus of the path;
`"species"`), otherwise the deepest level that exists in the NCBI
(`"unite_path"`; a level such as `"Eukaryota_kgd_Incertae_sedis"`, an
unknown kingdom within Eukaryota, counts as `"Eukaryota"`).

In both, the lineage is always the NCBI one (that of the taxid); the
names of the path only choose among homonyms: the one with more names of
the path in its NCBI lineage, in the same domain. References left
without a taxid have `rule` `"unmapped"` (or `"organelle_unmapped"`).

## See also

Other database functions:
[`make_blast_db()`](https://heronoh.github.io/BLASTr/reference/make_blast_db.md),
[`ncbi_blast_dbs`](https://heronoh.github.io/BLASTr/reference/ncbi_blast_dbs.md),
[`reference_dbs`](https://heronoh.github.io/BLASTr/reference/reference_dbs.md)

## Examples

``` r
if (FALSE) { # \dontrun{
h <- readLines(gzfile("SILVA_144_SSURef_NR99_tax_silva_trunc.fasta.gz"))
h <- h[startsWith(h, ">")]
tx <- reference_taxids(h, "SILVA", silva_taxonomy = "tax_slv_ssu_144.txt.gz")
table(tx$rule)
} # }
```
