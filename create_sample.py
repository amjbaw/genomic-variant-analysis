import gzip

# read first 1000 variants
input_file = "data/chr22.vcf.gz"
output_file = "data/chr22_sample.vcf"

print("Creating small sample file...")

with gzip.open(input_file, "rt") as f_in:
    with open(output_file, "w") as f_out:
        # Write all header lines
        for line in f_in:
            if line.startswith("#"):
                f_out.write(line)
            else:
                # Write first data line, then break
                f_out.write(line)
                break

        # Write next 999 variants (so 1000 total)
        for i, line in enumerate(f_in):
            if i >= 999:
                break
            f_out.write(line)

print(f"Done! Created {output_file} with 1000 variants")
