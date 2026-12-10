# A small NCBI taxonomy in the format of the taxonomy database of get_tax()
# (nodes, names, merged), for the SILVA and UNITE rules (cases from
# metabarcodeR, R/extension_db.R).
ref_taxonomy_db <- function(dir) {
  n <- data.frame(id = integer(), rank = character(), parent = integer(), name = character())
  add <- function(id, rank, parent, name) n[nrow(n) + 1L, ] <<- list(id, rank, parent, name)
  add(1, "no rank", 1, "root")
  add(2, "domain", 1, "Bacteria")
  add(1224, "phylum", 2, "Pseudomonadota")
  add(1236, "class", 1224, "Gammaproteobacteria")
  add(91347, "order", 1236, "Enterobacterales")
  add(543, "family", 91347, "Enterobacteriaceae")
  add(544, "genus", 543, "Citrobacter")
  add(546, "species", 544, "Citrobacter freundii")
  add(561, "genus", 543, "Escherichia")
  add(620, "genus", 543, "Shigella")
  add(72274, "order", 1236, "Pseudomonadales")
  add(135621, "family", 72274, "Pseudomonadaceae")
  add(286, "genus", 135621, "Pseudomonas")
  add(1239, "phylum", 2, "Bacillota")
  add(91061, "class", 1239, "Bacilli")
  add(186826, "order", 91061, "Lactobacillales")
  add(33958, "family", 186826, "Lactobacillaceae")
  add(2759736, "genus", 33958, "Lacticaseibacillus")
  add(47715, "species", 2759736, "Lacticaseibacillus rhamnosus")
  add(2759, "domain", 1, "Eukaryota")
  add(33090, "kingdom", 2759, "Viridiplantae")
  add(4575, "genus", 33090, "Zea")
  add(4577, "species", 4575, "Zea mays")
  add(4751, "kingdom", 2759, "Fungi")
  add(5204, "phylum", 4751, "Basidiomycota")
  add(155619, "class", 5204, "Agaricomycetes")
  add(452342, "order", 155619, "Russulales")
  add(5401, "family", 452342, "Russulaceae")
  add(5402, "genus", 5401, "Russula")
  add(299999, "species", 5402, "Russula vesca")
  add(456998, "genus", 4751, "Rhizoctonia")
  add(456999, "species", 456998, "Rhizoctonia solani")
  names <- data.frame(id = n$id, name = n$name, scientific = 1L, type = "scientific name")
  names <- rbind(names, data.frame(id = 47715, name = "Lactobacillus rhamnosus", scientific = 0L, type = "synonym"))
  f <- file.path(dir, "taxonomy.sqlite")
  con <- DBI::dbConnect(RSQLite::SQLite(), f)
  DBI::dbWriteTable(con, "nodes", n[, c("id", "rank", "parent")])
  DBI::dbWriteTable(con, "names", names)
  DBI::dbWriteTable(con, "merged", data.frame(old_id = 999546L, new_id = 546L))
  DBI::dbDisconnect(con)
  f
}

silva_test_headers <- c(
  "AB0001.1.1500 Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;Citrobacter;Citrobacter freundii",
  "HG0001.9.1343 Bacteria;Pseudomonadota;Gammaproteobacteria;Pseudomonadales;Pseudomonadaceae;Pseudomonas;Rhizoctonia solani",
  "UN0001.1.1400 Bacteria;Pseudomonadota;Gammaproteobacteria;Pseudomonadales;Pseudomonadaceae;Pseudomonas;uncultured bacterium",
  "EC0001.1.1400 Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;Escherichia-Shigella;uncultured Escherichia sp.",
  "CP0001.1.1400 Bacteria;Cyanobacteriota;Cyanobacteriia;Chloroplast;Zea mays",
  "LA0001.1.1500 Bacteria;Bacillota;Bacilli;Lactobacillales;Lactobacillaceae;Lacticaseibacillus;Lactobacillus rhamnosus",
  "AR0001.1.1400 Archaea;Foo;Bar;uncultured archaeon"
)

silva_test_ranks <- function() {
  p <- c(
    "Bacteria;", "Bacteria;Pseudomonadota;", "Bacteria;Pseudomonadota;Gammaproteobacteria;",
    "Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;",
    "Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;",
    "Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;Citrobacter;",
    "Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;Escherichia-Shigella;",
    "Bacteria;Pseudomonadota;Gammaproteobacteria;Pseudomonadales;",
    "Bacteria;Pseudomonadota;Gammaproteobacteria;Pseudomonadales;Pseudomonadaceae;",
    "Bacteria;Pseudomonadota;Gammaproteobacteria;Pseudomonadales;Pseudomonadaceae;Pseudomonas;",
    "Bacteria;Cyanobacteriota;", "Bacteria;Cyanobacteriota;Cyanobacteriia;", "Bacteria;Cyanobacteriota;Cyanobacteriia;Chloroplast;",
    "Bacteria;Bacillota;", "Bacteria;Bacillota;Bacilli;", "Bacteria;Bacillota;Bacilli;Lactobacillales;",
    "Bacteria;Bacillota;Bacilli;Lactobacillales;Lactobacillaceae;",
    "Bacteria;Bacillota;Bacilli;Lactobacillales;Lactobacillaceae;Lacticaseibacillus;",
    "Archaea;", "Archaea;Foo;", "Archaea;Foo;Bar;"
  )
  r <- c(
    "domain", "phylum", "class", "order", "family", "genus", "genus", "order", "family", "genus", "phylum", "class",
    "order", "phylum", "class", "order", "family", "genus", "domain", "phylum", "class"
  )
  data.frame(path = p, taxid = seq_along(p), rank = r, remark = "", release = "999", stringsAsFactors = FALSE)
}

unite_test_headers <- c(
  "Russula_vesca|UDB000001|SH0001.10FU|reps|k__Fungi;p__Basidiomycota;c__Agaricomycetes;o__Russulales;f__Russulaceae;g__Russula;s__Russula_vesca",
  "Russula_sp|UDB000002|SH0002.10FU|reps|k__Fungi;p__Basidiomycota;c__Agaricomycetes;o__Russulales;f__Russulaceae;g__Russula;s__Russula_sp",
  "Fungi_sp|UDB000003|SH0003.10FU|reps_singleton|k__Fungi;p__Fungi_phy_Incertae_sedis;c__Fungi_cls_Incertae_sedis;o__Fungi_ord_Incertae_sedis;f__Fungi_fam_Incertae_sedis;g__Fungi_gen_Incertae_sedis;s__Fungi_sp",
  "Eukaryota_sp|UDB000004|SH0004.10FU|reps_singleton|k__Eukaryota_kgd_Incertae_sedis;p__Eukaryota_phy_Incertae_sedis;c__Eukaryota_cls_Incertae_sedis;o__Eukaryota_ord_Incertae_sedis;f__Eukaryota_fam_Incertae_sedis;g__Eukaryota_gen_Incertae_sedis;s__Eukaryota_sp",
  "Ichthyosporia_sp|UDB000005|SH0005.10FU|reps|k__Ichthyosporia;p__Ichthyosporia_phy_Incertae_sedis;c__Ichthyosporia_cls_Incertae_sedis;o__Ichthyosporia_ord_Incertae_sedis;f__Ichthyosporia_fam_Incertae_sedis;g__Ichthyosporia_gen_Incertae_sedis;s__Ichthyosporia_sp"
)

testthat::test_that("reference_taxids, SILVA: species of the genus of the path, path, organelle, organism in the clade, joined genera", {
  db <- ref_taxonomy_db(withr::local_tempdir())
  r <- reference_taxids(paste0(">", silva_test_headers), "SILVA", silva_taxonomy = silva_test_ranks(), taxonomy_db = db)
  testthat::expect_equal(names(r), c("subject", "ncbi_taxid", "ncbi_name", "ncbi_rank", "rule", "matched_name", "source_name", "domain"))
  testthat::expect_equal(r$subject, sub(" .*", "", silva_test_headers))
  testthat::expect_equal(r$ncbi_taxid, c("546", "286", "286", "543", "4577", "47715", NA))
  testthat::expect_equal(r$rule, c(
    "species", "silva_path", "silva_path", "silva_path_lca", "organelle_species", "organism_in_path", "unmapped"
  ))
  # the host (Rhizoctonia in a path of Pseudomonas) does not count; "uncultured" takes the genus of the path
  testthat::expect_equal(r$source_name[2:3], c("Rhizoctonia solani", "uncultured bacterium"))
  testthat::expect_equal(r$ncbi_name[1:3], c("Citrobacter freundii", "Pseudomonas", "Pseudomonas"))
  testthat::expect_equal(r$ncbi_rank[c(1, 4)], c("species", "family"))
  # the taxonomy file of the release, gzipped, as downloaded
  f <- withr::local_tempfile(fileext = ".txt.gz")
  con <- gzfile(f, "w")
  utils::write.table(silva_test_ranks(), con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  close(con)
  testthat::expect_equal(reference_taxids(silva_test_headers, "SILVA", silva_taxonomy = f, taxonomy_db = db), r)
  testthat::expect_error(reference_taxids(silva_test_headers, "SILVA", taxonomy_db = db), "silva_taxonomy")
})

testthat::test_that("reference_taxids, UNITE: formal species, else the deepest level in the NCBI", {
  db <- ref_taxonomy_db(withr::local_tempdir())
  r <- reference_taxids(unite_test_headers, "UNITE", taxonomy_db = db)
  testthat::expect_equal(r$subject, sprintf("UDB%06d", 1:5))
  # "Eukaryota_kgd_Incertae_sedis": unknown kingdom within Eukaryota; a name not in the NCBI stays without a taxid
  testthat::expect_equal(r$ncbi_taxid, c("299999", "5402", "4751", "2759", NA))
  testthat::expect_equal(r$rule, c("species", "unite_path", "unite_path", "unite_path", "unmapped"))
  testthat::expect_equal(r$source_name, c("Russula vesca", "Russula sp", "Fungi sp", "Eukaryota sp", "Ichthyosporia sp"))
})

testthat::test_that("write_ref_db: NCBI name as the title, taxid 0 when unmapped, the rule in the table", {
  skip_if_no_blast()
  db <- ref_taxonomy_db(withr::local_tempdir())
  tax <- reference_taxids(unite_test_headers, "UNITE", taxonomy_db = db)
  out <- withr::local_tempdir()
  seqs <- rep("ACGTACGTACGTACGTACGTACGTACGTAC", 5)
  suppressWarnings(write_ref_db(out, "unite_test", make_unique_ids(tax$subject), seqs, tax))
  fa <- readLines(file.path(out, "unite_test.fasta"))
  testthat::expect_equal(fa[startsWith(fa, ">")], c(
    ">UDB000001 Russula vesca", ">UDB000002 Russula", ">UDB000003 Fungi", ">UDB000004 Eukaryota",
    ">UDB000005 Ichthyosporia sp"
  ))
  testthat::expect_equal(readLines(file.path(out, "unite_test.txt"))[c(1, 5)], c("UDB000001 299999", "UDB000005 0"))
  tt <- readr::read_tsv(file.path(out, "unite_test_taxids.tsv"), col_types = readr::cols(.default = "c"))
  testthat::expect_equal(tt$rule, tax$rule)
  testthat::expect_equal(tt$found_by[1:2], c("Russula vesca", "Russula"))
})

testthat::test_that("UNITE: the newest release of the set, with the singletons when asked", {
  page <- paste(
    "<li>UNITE general FASTA release for eukaryotes. Version 19.02.2025. UNITE Community. https://doi.org/10.15156/BIO/111</li>",
    "<li>UNITE general FASTA release for eukaryotes. Version 20.11.2026. UNITE Community. https://doi.org/10.15156/BIO/222</li>",
    "<li>UNITE general FASTA release for eukaryotes 2. Version 20.11.2026. UNITE Community. https://doi.org/10.15156/BIO/333</li>",
    "<li>UNITE general FASTA release for Fungi 2. Version 20.11.2026. UNITE Community. https://doi.org/10.15156/BIO/444</li>"
  )
  testthat::expect_equal(unite_doi_in_page(page, "eukaryotes"), "10.15156/BIO/222")
  testthat::expect_equal(unite_doi_in_page(page, "eukaryotes", singletons = TRUE), "10.15156/BIO/333")
  testthat::expect_equal(unite_doi_in_page(page, "fungi", singletons = TRUE), "10.15156/BIO/444")
  testthat::expect_error(unite_doi_in_page(page, "fungi"), "Fungi")
})

testthat::test_that("UNITE: the source file names the release of the citation", {
  cit <- "Abarenkov, Kessy (2026): UNITE general FASTA release for eukaryotes 2. UNITE Community. 10.15156/BIO/3671844"
  testthat::expect_equal(unite_release_label(cit, "eukaryotes"), "UNITE general FASTA release for eukaryotes 2")
  testthat::expect_equal(
    unite_release_label(sub("eukaryotes 2", "Fungi", cit), "fungi"), "UNITE general FASTA release for Fungi"
  )
  testthat::expect_equal(unite_release_label(NULL, "fungi"), "UNITE general FASTA release for fungi")
})

testthat::test_that("read_fasta_records joins lines; make_unique_ids dedups", {
  f <- withr::local_tempfile(fileext = ".fasta")
  writeLines(c(">a x y", "acg", "UU-", ">b", "TTT"), f)
  x <- read_fasta_records(f)
  testthat::expect_equal(x$header, c("a x y", "b"))
  testthat::expect_equal(x$seq, c("ACGUU", "TTT"))
  testthat::expect_equal(make_unique_ids(c("A1", "B 2", "A1")), c("A1", "B_2", "A1_2"))
})

testthat::test_that("the online taxonomy table has the columns of get_tax()", {
  xml <- xml2::read_xml(paste0(
    "<TaxaSet><Taxon><TaxId>9606</TaxId><ScientificName>Homo sapiens</ScientificName>",
    "<Rank>species</Rank><AkaTaxIds><TaxId>9999</TaxId></AkaTaxIds><LineageEx>",
    "<Taxon><TaxId>131567</TaxId><ScientificName>cellular organisms</ScientificName><Rank>no rank</Rank></Taxon>",
    "<Taxon><TaxId>2759</TaxId><ScientificName>Eukaryota</ScientificName><Rank>superkingdom</Rank></Taxon>",
    "<Taxon><TaxId>9605</TaxId><ScientificName>Homo</ScientificName><Rank>genus</Rank></Taxon>",
    "</LineageEx></Taxon></TaxaSet>"
  ))
  res <- online_tax_table(c("9606", "9999", "1234"), parse_taxa_xml(xml), tax_ranks_default)
  dir <- tiny_taxdump(withr::local_tempdir())
  db <- make_taxonomy_db(file.path(withr::local_tempdir(), "tax.sqlite"), taxdump = dir) |>
    suppressMessages()
  testthat::expect_equal(names(res), names(get_tax("9606", taxonomy_db = db)))
  testthat::expect_equal(res$found, c(TRUE, TRUE, FALSE))
  testthat::expect_equal(res$merged_into, c(NA, "9606", NA))
  testthat::expect_equal(res$domain[1:2], c("Eukaryota", "Eukaryota"))
  testthat::expect_equal(res$genus[1], "Homo")
  testthat::expect_equal(res$lineage[1], "Eukaryota; Homo; Homo sapiens")
  testthat::expect_equal(res$lineage_taxids[1], "2759; 9605; 9606")
})

testthat::test_that("get_tax_by_taxID and get_tax_by_name ask the NCBI", {
  testthat::skip_on_cran()
  testthat::skip_if_offline("eutils.ncbi.nlm.nih.gov")
  res <- get_tax_by_taxID(c("9606", "10090"))
  testthat::expect_equal(res$sci_name, c("Homo sapiens", "Mus musculus"))
  testthat::expect_equal(res$genus, c("Homo", "Mus"))
  nm <- get_tax_by_name(c("Homo sapiens", "human"))
  testthat::expect_equal(nm$taxid, c("9606", "9606"))
  testthat::expect_equal(nm$matched_by, c("scientific name", "other name"))
})

testthat::test_that("list_ncbi_blast_dbs lists the NCBI databases", {
  testthat::skip_on_cran()
  testthat::skip_if_offline("ftp.ncbi.nlm.nih.gov")
  dbs <- list_ncbi_blast_dbs()
  testthat::expect_true(all(c("core_nt", "16S_ribosomal_RNA") %in% dbs$db))
  testthat::expect_true(all(c("db", "type", "size_gb", "last_updated") %in% names(dbs)))
})
