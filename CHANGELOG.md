# Changelog

## Unreleased

- New command `synltr view`: a genome browser of a genotype run on assemblies, written as a page that opens in any
  current web browser from disk (no server, no internet) or as one HTML file (`--single-file`). Every locus along
  any genome's sequences, one row per genome: zoomed in, each genome's state per locus; zoomed out, per pixel the
  share present, absent and missing, the fraction present, or the share that differs from the followed genome. Click
  a locus for its position and state in every genome, and follow another genome from there; search regions, loci,
  elements and families; filter loci; hide and reorder genomes; a summary of the loci in view (how many genomes
  carry each, per-genome counts); extra tracks (`--track`: GFF3, BED, bedGraph, or files dropped on the open page);
  names per locus (`--names`); export the view as SVG or PNG with its legend, the loci in view as TSV, or a link to
  the view. It reads only the data files of the sequences on screen. `docs/outputs.md` lists its files.

## 0.2.0 (2026-11-23)

The first release of the `synltr` package: one command that genotypes LTR retrotransposon insertions across genome
assemblies and from long reads, tests for gene flow with them, and finds the subgenomes of a polyploid
([README.md](README.md)).

- The scripts this repository held before (`module1.py`, `module2.py`, `module2/ltrharvest_wrapper2.sh` and their
  helpers) moved to `legacy/` with their code unchanged. They still run from there and are no longer maintained;
  [legacy/README.md](legacy/README.md) indexes them. The package does not use them.
- Version 0.1.0 was a development version and was not published.
