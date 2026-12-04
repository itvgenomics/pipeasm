import re

def parse_scaffolding_summary(sample, hap):

    if hap == 1:
        # Read the text file
        with open(f"results/Scaffolding/Scaffolding_stats/Compleasm/Hap1/{sample}.summary.txt", "r") as file:
            file_content = file.read()
    elif hap == 2:
        with open(f"results/Scaffolding/Scaffolding_stats/Compleasm/Hap2/{sample}.summary.txt", "r") as file:
            file_content = file.read()
    elif hap == "prim":
        with open(f"results/Scaffolding/Scaffolding_stats/Compleasm/Primary/{sample}.summary.txt", "r") as file:
            file_content = file.read()
    elif hap == "alt":
        with open(f"results/Scaffolding/Scaffolding_stats/Compleasm/Alternative/{sample}.summary.txt", "r") as file:
            file_content = file.read()

    # Regular expression patterns
    lineage_pattern = r"## lineage:\s*(\w+)"
    n_number_pattern = r"N:(\d+)"

    # Find lineage
    lineage_match = re.search(lineage_pattern, file_content)
    if lineage_match:
        lineage = lineage_match.group(1)

    # Find N number
    n_number_match = re.search(n_number_pattern, file_content)
    if n_number_match:
        n_number = int(n_number_match.group(1))

    return lineage, n_number

def add_blobtools_header(table, buscodb, n_busco):
    """Return the Compleasm table with the header lines BlobToolkit reads.

    BlobToolkit takes line 1 as the BUSCO version (it must be 4 or later),
    line 2 as the lineage dataset and line 3 as the column names. Compleasm
    0.2.10 and later already write their own version and lineage lines, so the
    lineage line is kept when present and the version line is replaced.
    """
    version_line = "# BUSCO version is: 5.0.0\n"
    lineage_line = (
        f"# The lineage dataset is: {buscodb} (Creation date: 2021-02-19, "
        f"number of species: 4085, number of BUSCOs: {n_busco})\n"
    )
    body = []
    for line in table:
        if line.startswith("# The lineage dataset is:"):
            lineage_line = line
        elif not line.startswith("#") or line.startswith("# Busco id"):
            body.append(line)
    return [version_line, lineage_line] + body

def edit_scaffolding_table(buscodb, n_busco, sample, hap):
    if hap == 1:
        # Open the file and read existing content
        with open(
            f"results/Scaffolding/Scaffolding_stats/Compleasm/Hap1/{buscodb}/full_table_busco_format.tsv",
            "r",
        ) as file:
            existing_content = file.readlines()

        # Add the header lines BlobToolkit expects
        updated_content = add_blobtools_header(existing_content, buscodb, n_busco)

        # Write the updated content back to the file
        with open(
            f"results/Scaffolding/Scaffolding_stats/Compleasm/Hap1/{sample}.full_table_busco_format_edit.tsv",
            "w",
        ) as outfile:
            outfile.writelines(updated_content)

    elif hap == 2:
        # Open the file and read existing content
        with open(
            f"results/Scaffolding/Scaffolding_stats/Compleasm/Hap2/{buscodb}/full_table_busco_format.tsv",
            "r",
        ) as file:
            existing_content = file.readlines()

        # Add the header lines BlobToolkit expects
        updated_content = add_blobtools_header(existing_content, buscodb, n_busco)

        # Write the updated content back to the file
        with open(
            f"results/Scaffolding/Scaffolding_stats/Compleasm/Hap2/{sample}.full_table_busco_format_edit.tsv",
            "w",
        ) as outfile:
            outfile.writelines(updated_content)

    elif hap == "prim":
        # Open the file and read existing content
        with open(
            f"results/Scaffolding/Scaffolding_stats/Compleasm/Primary/{buscodb}/full_table_busco_format.tsv",
            "r",
        ) as file:
            existing_content = file.readlines()

        # Add the header lines BlobToolkit expects
        updated_content = add_blobtools_header(existing_content, buscodb, n_busco)

        # Write the updated content back to the file
        with open(
            f"results/Scaffolding/Scaffolding_stats/Compleasm/Primary/{sample}.full_table_busco_format_edit.tsv",
            "w",
        ) as outfile:
            outfile.writelines(updated_content)

    elif hap == "alt":
        # Open the file and read existing content
        with open(
            f"results/Scaffolding/Scaffolding_stats/Compleasm/Alternative/{buscodb}/full_table_busco_format.tsv",
            "r",
        ) as file:
            existing_content = file.readlines()

        # Add the header lines BlobToolkit expects
        updated_content = add_blobtools_header(existing_content, buscodb, n_busco)

        # Write the updated content back to the file
        with open(
            f"results/Scaffolding/Scaffolding_stats/Compleasm/Alternative/{sample}.full_table_busco_format_edit.tsv",
            "w",
        ) as outfile:
            outfile.writelines(updated_content)

if snakemake.config['diff_species_hic'].lower() == 'yes':
    # Primary assembly
    buscodb, n_busco = parse_scaffolding_summary(snakemake.config['sample'], "prim")
    edit_scaffolding_table(buscodb, n_busco, snakemake.config['sample'], "prim")

    # Alternative assembly
    buscodb, n_busco = parse_scaffolding_summary(snakemake.config['sample'], "alt")
    edit_scaffolding_table(buscodb, n_busco, snakemake.config['sample'], "alt")
else:
    # Hap1
    buscodb, n_busco = parse_scaffolding_summary(snakemake.config['sample'], 1)
    edit_scaffolding_table(buscodb, n_busco, snakemake.config['sample'], 1)

    # Hap2
    buscodb, n_busco = parse_scaffolding_summary(snakemake.config['sample'], 2)
    edit_scaffolding_table(buscodb, n_busco, snakemake.config['sample'], 2)
