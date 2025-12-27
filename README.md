# Genomic Variant Analysis

A Python-based bioinformatics tool for analyzing genomic variants from VCF files.

# Project Overview

This Python script analyzes genomic variant data to identify:

- SNPs (single nucleotide polymorphisms)
- Insertions
- Deletions

It then creates some basic visualizations and a summary report.

## Technologies Used

- Python 3.14
- pandas
- matplotlib
- seaborn

## 📁 Project Structure

```
genomic-variant-analysis/
├── data/                          # input VCF files
│   ├── chr22.vcf.gz              # raw data from 1000 Genomes
│   └── chr22_sample.vcf          # sample dataset (1000 variants)
├── outputs/                       # analysis results
│   ├── variant_analysis.png      # visualization plots
│   └── analysis_report.txt       # summary report
├── analysis.py                    # main analysis script
├── create_sample.py              # utility to create sample data
├── requirements.txt              # python dependencies
└── README.md                     # this file!
```

## How to Run

1. Install the required packages:

```bash
pip install -r requirements.txt
```

2. Run the analysis:

```bash
python analysis.py
```

3. Check the `outputs/` folder for results

## Data Source

The data comes from the [1000 Genomes Project](https://www.internationalgenome.org/), which is a public database of human genetic variation. I'm using a small sample of 1,000 variants from chromosome 22.

## Sample Results

From analyzing 1,000 variants:

- 961 SNPs (96.1%)
- 10 insertions (1.0%)
- 29 deletions (2.9%)

The script generates 4 plots showing variant distributions and a text report with detailed statistics.

## Future Improvements

Some ideas I would like to explore:

- Add filtering by quality scores
- Compare variants across multiple samples
- A simple web interface

---

**Contact:** amjbaw@gmail.com
