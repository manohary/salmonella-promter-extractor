# Salmonella Promoter Extractor

Extract candidate promoter regions upstream of annotated CDS features in a
*Salmonella enterica* serovar Typhimurium genome.

The pipeline starts from the translational start codon annotated for each CDS,
walks upstream in a strand-aware way, searches for canonical bacterial promoter
motifs, and writes a CSV containing the 150 bp upstream sequence.

## Biological Logic

For each CDS:

1. Read the CDS coordinates from an NCBI GFF3 annotation file.
2. Identify the translational start site:
   - `+` strand: CDS `start`
   - `-` strand: CDS `end`
3. Extract the 150 bp region upstream of that start site.
4. Scan the upstream region for:
   - **-10 / TATA-like box**: `TATAAT`
   - **-35 box**: `TTGACA`
5. Output one CSV row per CDS.

The extracted promoter sequence is always reported in the gene-oriented direction,
so `position 150` is closest to the start codon and `position 1` is farthest
upstream.

## Inputs

Expected NCBI-style files:

```text
data/genome.fna
data/annotation.gff
```

You can download these from an NCBI RefSeq assembly page for
*Salmonella enterica* subsp. *enterica* serovar Typhimurium.

## Quick Start

```bash
python3 -m venv .venv
source .venv/bin/activate
PYTHONPATH=src python -m promoter_extractor.cli \
  --genome data/genome.fna \
  --gff data/annotation.gff \
  --output results/salmonella_promoters.csv
```

Run the included toy example:

```bash
PYTHONPATH=src python -m promoter_extractor.cli \
  --genome examples/toy_genome.fna \
  --gff examples/toy_annotation.gff \
  --output results/toy_promoters.csv
```

## CSV Output Columns

| Column | Description |
|---|---|
| `seqid` | Contig/chromosome ID from the GFF3 file |
| `cds_start` | CDS start coordinate, 1-based inclusive |
| `cds_end` | CDS end coordinate, 1-based inclusive |
| `strand` | `+` or `-` |
| `gene` | Gene name if available |
| `locus_tag` | NCBI locus tag if available |
| `product` | CDS product annotation if available |
| `translational_start` | Strand-aware start codon coordinate |
| `upstream_start` | Genomic start of extracted upstream window |
| `upstream_end` | Genomic end of extracted upstream window |
| `upstream_length` | Length of extracted region |
| `promoter_sequence_5to3` | Upstream sequence in gene-oriented direction |
| `tata_box_hits` | Semicolon-separated TATAAT motif positions |
| `minus35_hits` | Semicolon-separated TTGACA motif positions |
| `best_tata_box` | TATAAT hit closest to expected -10 region |
| `best_minus35_box` | TTGACA hit closest to expected -35 region |

Motif positions are 1-based coordinates within `promoter_sequence_5to3`.

## Notes And Caveats

This is a motif-based candidate extractor, not a full promoter predictor.
Bacterial promoters are variable, sigma-factor-specific, and context-dependent.
For stronger analysis, add degenerate motif matching, transcription start site
data, RNA-seq support, or promoter prediction models.

## Repository Structure

```text
salmonella-promoter-extractor/
  src/promoter_extractor/
    cli.py
    fasta.py
    gff.py
    promoter.py
  examples/
    toy_genome.fna
    toy_annotation.gff
  tests/
    test_promoter.py
```
