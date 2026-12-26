# variant-annotator

Predicts what a DNA variant does to a protein, in plain Python with no dependencies.

It classifies substitutions and indels as missense, synonymous, stop gained or lost, start lost, frameshift, in-frame insertion or deletion, splice site, exon boundary or non-coding, and reports the protein position. It rejects variants whose reference allele does not match the genome.

## Run

```bash
python3 annotate.py toy.fa variants.tsv --exons 4-12,23-31
python3 -m unittest
```

`variants.tsv` has three tab-separated columns: position, reference allele, alternate allele (VCF coordinates).

## Limits

The example gene is made up. It handles one forward-strand transcript, coding exons only, and simplified protein notation that is not full HGVS. It is a learning tool, not for clinical interpretation; use Ensembl VEP or a similar validated annotator for real data.
