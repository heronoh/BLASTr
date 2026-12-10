# Package index

## All functions

- [`as_blast_long()`](https://heronoh.github.io/BLASTr/reference/as_blast_long.md)
  : Convert BLASTr results to the long format
- [`blast_job()`](https://heronoh.github.io/BLASTr/reference/blast_job.md)
  [`blast_job_status()`](https://heronoh.github.io/BLASTr/reference/blast_job.md)
  [`blast_job_cancel()`](https://heronoh.github.io/BLASTr/reference/blast_job.md)
  [`blast_job_resume()`](https://heronoh.github.io/BLASTr/reference/blast_job.md)
  [`blast_job_result()`](https://heronoh.github.io/BLASTr/reference/blast_job.md)
  : Background BLAST jobs
- [`blast_lca()`](https://heronoh.github.io/BLASTr/reference/blast_lca.md)
  : Consensus lowest common ancestor of the best BLAST hits
- [`blast_log_path()`](https://heronoh.github.io/BLASTr/reference/blast_log_path.md)
  [`read_blast_log()`](https://heronoh.github.io/BLASTr/reference/blast_log_path.md)
  : Log of BLAST searches
- [`blast_strategy()`](https://heronoh.github.io/BLASTr/reference/blast_strategy.md)
  : Plan the BLAST search strategy
- [`blast_summary()`](https://heronoh.github.io/BLASTr/reference/blast_summary.md)
  : Summary of the BLAST hits of each sequence
- [`check_hits()`](https://heronoh.github.io/BLASTr/reference/check_hits.md)
  : Check the agreement of the best BLAST hits
- [`exit_codes()`](https://heronoh.github.io/BLASTr/reference/exit_codes.md)
  : Exit codes and standard error of the BLAST runs
- [`extend_ties()`](https://heronoh.github.io/BLASTr/reference/extend_ties.md)
  : Search again the sequences whose tie was cut
- [`get_blast_results()`](https://heronoh.github.io/BLASTr/reference/get_blast_results.md)
  : Search one sequence with BLAST, as a table
- [`get_blastr_cache()`](https://heronoh.github.io/BLASTr/reference/get_blastr_cache.md)
  : Path in the BLASTr cache directory
- [`get_fasta_header()`](https://heronoh.github.io/BLASTr/reference/get_fasta_header.md)
  : Header of a subject in a BLAST database
- [`get_tax()`](https://heronoh.github.io/BLASTr/reference/get_tax.md) :
  Taxonomy of NCBI taxids from a local database
- [`get_tax_by_taxID()`](https://heronoh.github.io/BLASTr/reference/get_tax_online.md)
  [`get_tax_by_name()`](https://heronoh.github.io/BLASTr/reference/get_tax_online.md)
  [`parallel_get_tax()`](https://heronoh.github.io/BLASTr/reference/get_tax_online.md)
  : Taxonomy from the NCBI online, without a local database
- [`has_blast()`](https://heronoh.github.io/BLASTr/reference/has_blast.md)
  : Is BLAST+ ready for BLASTr?
- [`has_taxonomy_db()`](https://heronoh.github.io/BLASTr/reference/has_taxonomy_db.md)
  : Is there a taxonomy database for get_tax()?
- [`install_dependencies()`](https://heronoh.github.io/BLASTr/reference/install_dependencies.md)
  : Install BLAST+ in a conda environment
- [`make_blast_db()`](https://heronoh.github.io/BLASTr/reference/make_blast_db.md)
  : Build a BLAST database from a FASTA file
- [`make_taxonomy_db()`](https://heronoh.github.io/BLASTr/reference/make_taxonomy_db.md)
  : Build the local taxonomy database
- [`list_ncbi_blast_dbs()`](https://heronoh.github.io/BLASTr/reference/ncbi_blast_dbs.md)
  [`download_blast_db()`](https://heronoh.github.io/BLASTr/reference/ncbi_blast_dbs.md)
  : BLAST databases of the NCBI
- [`parallel_blast()`](https://heronoh.github.io/BLASTr/reference/parallel_blast.md)
  : Search sequences with BLAST in parallel
- [`parallel_blast_hsps()`](https://heronoh.github.io/BLASTr/reference/parallel_blast_hsps.md)
  : Search sequences with BLAST and return every HSP
- [`parallel_blast_old()`](https://heronoh.github.io/BLASTr/reference/parallel_blast_old.md)
  **\[deprecated\]** : Run parallel BLAST for a set of sequences.
- [`parse_fasta()`](https://heronoh.github.io/BLASTr/reference/parse_fasta.md)
  : Read the sequences of a FASTA file
- [`make_unite_db()`](https://heronoh.github.io/BLASTr/reference/reference_dbs.md)
  [`make_silva_db()`](https://heronoh.github.io/BLASTr/reference/reference_dbs.md)
  : UNITE and SILVA as BLAST databases
- [`reference_taxids()`](https://heronoh.github.io/BLASTr/reference/reference_taxids.md)
  : NCBI taxids of the references of SILVA and UNITE
- [`run_blast()`](https://heronoh.github.io/BLASTr/reference/run_blast.md)
  : Search one sequence with BLAST, raw output
- [`similarity_score()`](https://heronoh.github.io/BLASTr/reference/similarity_score.md)
  : Similarity score of BLAST hits
- [`uninformative_references()`](https://heronoh.github.io/BLASTr/reference/uninformative_references.md)
  : References that do not inform the identification
