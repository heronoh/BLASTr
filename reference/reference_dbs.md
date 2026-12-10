# UNITE and SILVA as BLAST databases

Download the reference databases UNITE (ITS of fungi and other
eukaryotes) and SILVA (SSU rRNA, 16S/18S) and format them as BLAST
databases that work like the ones of the NCBI in BLASTr: each sequence
has an NCBI taxid (so
[`get_tax()`](https://heronoh.github.io/BLASTr/reference/get_tax.md),
[`blast_lca()`](https://heronoh.github.io/BLASTr/reference/blast_lca.md)
and the summaries work), its accession as the subject id, and the NCBI
name of its taxid as the subject header.

The taxid comes from the classification curated by UNITE or SILVA (rules
in
[`reference_taxids()`](https://heronoh.github.io/BLASTr/reference/reference_taxids.md)):

- `make_unite_db()`: the UNITE "general FASTA release" (representative
  and reference sequences of the species hypotheses, SH), for all
  eukaryotes or only fungi. The taxid is that of the species when it has
  a formal name, else that of the deepest level of the UNITE
  classification found in the NCBI taxonomy (the genus, the family...).

- `make_silva_db()`: SILVA SSU Ref NR99, with RNA converted to DNA. The
  SILVA path is curated down to the genus, but the organism of the
  record is not (often "uncultured bacterium", sometimes the host): the
  taxid is that of the species when the organism is a species of the
  genus of the path (for chloroplasts and mitochondria, the owner of the
  organelle), else that of the deepest name of the path found in the
  NCBI taxonomy.

The table `<name>_taxids.tsv`, next to the database, records for each
sequence the taxid, its NCBI name and rank, the rule that gave it, the
name it was found by, and the UNITE or SILVA classification.

Both databases are licensed under CC BY 4.0: cite the release (the DOI
is printed and kept in `<name>_source.txt`).

## Usage

``` r
make_unite_db(
  dir,
  set = c("eukaryotes", "fungi"),
  doi = NULL,
  singletons = FALSE,
  untrimmed = FALSE,
  taxonomy_db = NULL
)

make_silva_db(dir, release = "current", taxonomy_db = NULL)
```

## Arguments

- dir:

  Directory where the database directory is created.

- set:

  UNITE: `"eukaryotes"` (all eukaryotes) or `"fungi"`.

- doi:

  UNITE: the DOI of a general FASTA release (e.g.
  `"10.15156/BIO/3671843"`); `NULL` takes the newest one of `set` listed
  at <https://unite.ut.ee/repository.php>.

- singletons:

  UNITE: the release that also has the singletons ("eukaryotes 2" or
  "Fungi 2" in the UNITE repository), with more species. Used when `doi`
  is `NULL`.

- untrimmed:

  UNITE: the sequences as deposited, with the flanking rRNA (the "\_dev"
  file of the release), so amplicons that reach the 18S, the 5.8S or the
  28S are covered; `FALSE` keeps only the ITS, as extracted by UNITE.

- taxonomy_db:

  Taxonomy database to find the taxids from names (see
  [`get_tax()`](https://heronoh.github.io/BLASTr/reference/get_tax.md));
  `NULL` uses (or builds) the current one.

- release:

  SILVA: release number (e.g. `"138.2"`), or `"current"`.

## Value

The path of the database (as `db_path` of
[`parallel_blast()`](https://heronoh.github.io/BLASTr/reference/parallel_blast.md)),
invisibly.

## See also

Other database functions:
[`make_blast_db()`](https://heronoh.github.io/BLASTr/reference/make_blast_db.md),
[`ncbi_blast_dbs`](https://heronoh.github.io/BLASTr/reference/ncbi_blast_dbs.md),
[`reference_taxids()`](https://heronoh.github.io/BLASTr/reference/reference_taxids.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# downloads UNITE and SILVA and builds the BLAST databases
its <- make_unite_db("~/blast_databases")
ssu <- make_silva_db("~/blast_databases")
parallel_blast(seqs, db_path = its, total_cores = 8)
} # }
```
