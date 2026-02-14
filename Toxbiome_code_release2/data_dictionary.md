# Data dictionary (schemas only; no data)

## 1) ITS sequence table (`its_seqtab_rds`)
- File: RDS
- Object: numeric matrix / data.frame
- Shape: **samples × ASVs**
- Row names: `SampleID` (character), matching `metadata`
- Column names: ASV identifiers (must match taxonomy row names)

## 2) ITS taxonomy table (`its_taxa_rds`)
- File: RDS
- Object: matrix / data.frame
- Shape: **ASVs × taxonomy ranks**
- Row names: ASV identifiers (must match sequence table column names)
- Required column: `Genus`
- Recommended columns: `Kingdom`, `Phylum`, `Class`, `Order`, `Family`, `Genus`, `Species`

## 3) Metadata + toxins (`toxin_xlsx`)
- File: Excel
- Table columns (minimum):
  - `SampleID` (unique; matches seqtab row names)
  - `Location` (e.g., Backweston, Limavady)
  - `Treatment` (e.g., Treated, Untreated)
- Toxin columns expected (configurable):
  - `deoxynivalenol`, `zearalenone`, `T2+HT2`, `beauvericin`, `enniatins`

## 4) Optional BLAST results (species-resolution module)
If you add the Fusarium species-resolution module later, provide a BLAST table with:
- columns: `qseqid`, `pident`, `bitscore`, `stitle` (or `species`)
- apply high-confidence filtering at `pident >= 99` (configurable).
