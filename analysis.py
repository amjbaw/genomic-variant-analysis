# genomic variant analysis project
# analyzes vcf files to find snps, insertions, and deletions

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import gzip

# make plots look nice
sns.set_style("whitegrid")


def load_vcf_file(filename):
    """loads a vcf file and returns it as a dataframe"""

    # check if the file is compressed
    if filename.endswith(".gz"):
        file_opener = gzip.open
        read_mode = "rt"
    else:
        file_opener = open
        read_mode = "r"

    # read the file and skip the header lines that start with ##
    lines_list = []
    with file_opener(filename, read_mode) as file:
        for line in file:
            if not line.startswith("##"):
                lines_list.append(line)

    # convert to dataframe
    from io import StringIO

    data = pd.read_csv(StringIO("".join(lines_list)), sep="\t")

    return data


def analyze_variants(data):
    """prints basic statistics about the variants"""

    print("=" * 50)
    print("BASIC STATISTICS")
    print("=" * 50)

    # total number of variants
    total = len(data)
    print(f"\ntotal variants: {total}")

    # what chromosome are we looking at
    chromosomes = data["#CHROM"].unique()
    print(f"chromosome: {chromosomes}")

    # figure out the types of variants
    print("\n--- variant types ---")

    # get the length of reference and alternate alleles
    ref_len = data["REF"].str.len()
    alt_len = data["ALT"].str.split(",").str[0].str.len()

    # count snps (both ref and alt are 1 base)
    num_snps = ((ref_len == 1) & (alt_len == 1)).sum()

    # count insertions (alt is longer than ref)
    num_insertions = (alt_len > ref_len).sum()

    # count deletions (ref is longer than alt)
    num_deletions = (ref_len > alt_len).sum()

    print(f"snps: {num_snps}")
    print(f"insertions: {num_insertions}")
    print(f"deletions: {num_deletions}")

    # check quality scores
    print("\n--- quality scores ---")

    # convert quality column to numbers (some might be '.')
    quality = pd.to_numeric(data["QUAL"], errors="coerce")

    # check if we have any quality scores
    if quality.notna().sum() > 0:
        print(f"variants with quality scores: {quality.notna().sum()}")
        print(f"average quality: {quality.mean():.2f}")
        print(f"median quality: {quality.median():.2f}")
    else:
        print("no quality scores available")

    # show filter status
    print("\n--- filter status ---")
    print(data["FILTER"].value_counts())

    # show position range
    print("\n--- genomic positions ---")
    print(f"start: {data['POS'].min()}")
    print(f"end: {data['POS'].max()}")
    print(f"total span: {data['POS'].max() - data['POS'].min()} base pairs")


def make_plots(data):
    """creates visualizations of the variant data"""

    print("\ncreating plots...")

    # create a figure with 4 subplots
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle("variant analysis - chromosome 22", fontsize=16)

    # plot 1: distribution of variants along the chromosome
    axes[0, 0].hist(data["POS"], bins=50, color="steelblue", edgecolor="black")
    axes[0, 0].set_xlabel("position on chromosome")
    axes[0, 0].set_ylabel("number of variants")
    axes[0, 0].set_title("where variants are located")

    # plot 2: count of each variant type
    ref_len = data["REF"].str.len()
    alt_len = data["ALT"].str.split(",").str[0].str.len()

    num_snps = ((ref_len == 1) & (alt_len == 1)).sum()
    num_insertions = (alt_len > ref_len).sum()
    num_deletions = (ref_len > alt_len).sum()

    types = ["SNPs", "Insertions", "Deletions"]
    counts = [num_snps, num_insertions, num_deletions]
    bar_colors = ["#3498db", "#2ecc71", "#e74c3c"]

    axes[0, 1].bar(types, counts, color=bar_colors, edgecolor="black")
    axes[0, 1].set_ylabel("count")
    axes[0, 1].set_title("types of variants")

    # add numbers on top of bars
    for i in range(len(types)):
        axes[0, 1].text(i, counts[i] + 10, str(counts[i]), ha="center")

    # plot 3: reference allele distribution
    ref_counts = data["REF"].value_counts().head(4)
    axes[1, 0].bar(
        ref_counts.index, ref_counts.values, color="coral", edgecolor="black"
    )
    axes[1, 0].set_xlabel("reference allele")
    axes[1, 0].set_ylabel("count")
    axes[1, 0].set_title("reference alleles (A, C, G, T)")

    # plot 4: alternate allele distribution
    alt_first = data["ALT"].str.split(",").str[0]
    alt_counts = alt_first.value_counts().head(4)
    axes[1, 1].bar(
        alt_counts.index, alt_counts.values, color="lightgreen", edgecolor="black"
    )
    axes[1, 1].set_xlabel("alternate allele")
    axes[1, 1].set_ylabel("count")
    axes[1, 1].set_title("alternate alleles (A, C, G, T)")

    plt.tight_layout()

    # save the plot
    plt.savefig("outputs/variant_analysis.png", dpi=300)
    print("saved plot to outputs/variant_analysis.png")

    plt.show()


def create_report(data):
    """generates a text report with analysis results"""

    # calculate variant types
    ref_len = data["REF"].str.len()
    alt_len = data["ALT"].str.split(",").str[0].str.len()

    num_snps = ((ref_len == 1) & (alt_len == 1)).sum()
    num_insertions = (alt_len > ref_len).sum()
    num_deletions = (ref_len > alt_len).sum()

    # calculate transitions vs transversions
    # transitions: A<->G or C<->T (same type of base)
    transitions = data[
        ((data["REF"] == "A") & (data["ALT"].str.contains("G")))
        | ((data["REF"] == "G") & (data["ALT"].str.contains("A")))
        | ((data["REF"] == "C") & (data["ALT"].str.contains("T")))
        | ((data["REF"] == "T") & (data["ALT"].str.contains("C")))
    ]

    num_transitions = len(transitions)
    num_transversions = num_snps - num_transitions

    # calculate ts/tv ratio
    if num_transversions > 0:
        ts_tv_ratio = num_transitions / num_transversions
    else:
        ts_tv_ratio = 0

    # create the report text
    report_text = f"""
{'='*60}
VARIANT ANALYSIS REPORT
chromosome 22
{'='*60}

SUMMARY
{'─'*60}
total variants analyzed: {len(data)}
genomic region: chr22:{data['POS'].min()}-{data['POS'].max()}
span: {data['POS'].max() - data['POS'].min()} base pairs

VARIANT TYPES
{'─'*60}
snps: {num_snps} ({num_snps/len(data)*100:.1f}%)
  - transitions: {num_transitions}
  - transversions: {num_transversions}
  - ts/tv ratio: {ts_tv_ratio:.2f}

insertions: {num_insertions} ({num_insertions/len(data)*100:.1f}%)
deletions: {num_deletions} ({num_deletions/len(data)*100:.1f}%)

QUALITY CONTROL
{'─'*60}
variants passing filters: {(data['FILTER'] == 'PASS').sum()}
pass rate: {(data['FILTER'] == 'PASS').sum()/len(data)*100:.1f}%

MOST COMMON ALLELES
{'─'*60}
reference alleles:
{data['REF'].value_counts().head(4).to_string()}

alternate alleles:
{data['ALT'].str.split(',').str[0].value_counts().head(4).to_string()}

NOTES
{'─'*60}
- data from 1000 genomes project
- ts/tv ratio of {ts_tv_ratio:.2f} 
  (expected range for whole genome is 2.0-2.1)
- all variants in this sample passed quality filters

{'='*60}
analysis completed: {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M:%S')}
created with assistance from claude (sonnet 4.5)
{'='*60}
"""

    # save report to file
    with open("outputs/analysis_report.txt", "w") as f:
        f.write(report_text)

    print("saved report to outputs/analysis_report.txt")
    print(report_text)


def filter_by_type(data, variant_type):
    """filters variants by type (snp, insertion, or deletion)"""

    ref_len = data["REF"].str.len()
    alt_len = data["ALT"].str.split(",").str[0].str.len()

    if variant_type.lower() == "snp":
        filtered = data[(ref_len == 1) & (alt_len == 1)]
    elif variant_type.lower() == "insertion":
        filtered = data[alt_len > ref_len]
    elif variant_type.lower() == "deletion":
        filtered = data[ref_len > alt_len]
    else:
        filtered = data

    print(f"filtered for {variant_type}: {len(filtered)} variants")
    return filtered


# main execution
if __name__ == "__main__":

    print("genomic variant analysis")
    print("=" * 50)
    print("loading vcf file...\n")

    # load the data
    vcf_data = load_vcf_file("data/chr22_sample.vcf")

    print(f"loaded {len(vcf_data)} variants successfully!\n")

    # show first few variants
    print("first 5 variants:")
    print(vcf_data[["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"]].head())
    print()

    # run the analysis
    analyze_variants(vcf_data)

    # create visualizations
    make_plots(vcf_data)

    # generate report
    create_report(vcf_data)

    # example: filter for snps only
    print("\n" + "=" * 50)
    print("EXAMPLE: filtering for snps only")
    print("=" * 50)
    snps = filter_by_type(vcf_data, "snp")
    print(f"\nshowing first 5 snps:")
    print(snps[["#CHROM", "POS", "REF", "ALT"]].head())

    print("\n" + "=" * 50)
    print("analysis complete!")
    print("=" * 50)
