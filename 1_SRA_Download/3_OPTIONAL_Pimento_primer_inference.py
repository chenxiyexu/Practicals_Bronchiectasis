#These scripts were written by Chen Xi Ye Xu as part of her Master´s Thesis 
# for UAM - Master of Bioinformatics and Computational Biology. 


#Load the neccesary libraries.
from pathlib import Path
import subprocess
import pandas as pd
import matplotlib.pyplot as plt
from collections import Counter


#1)Setting up directories. 
sequence_dir = Path("./Sequences")

pimento_output = Path("./Pimento_results")
pimento_output.mkdir(parents = True, exist_ok = True)

logs_dir = pimento_output / "logs"
logs_dir.mkdir(exist_ok = True)


#2)Get all .fastq files. 
fastq_files = sorted(sequence_dir.glob("*.fastq"))

print(f"Found {len(fastq_files)} FASTQ files!")

results = []


#3) Running Pimento on each file. 
for fastq in fastq_files:

    sample = fastq.stem

    print(f"\nProcessing: {sample}")

    output_prefix = pimento_output / sample

    #PIMENTO command
    command = [
        "pimento",
        "std",
        "-i", str(fastq),
        "-o", str(output_prefix)]

    #Execute PIMENTO and capture terminal output
    process = subprocess.run(
        command,
        capture_output = True,
        text = True)

    #Save complete terminal output
    log_file = logs_dir / f"{sample}_log.txt"

    with open(log_file, "w") as log:

        log.write("COMMAND:\n")
        log.write(" ".join(command) + "\n\n")

        log.write("STANDARD OUTPUT:\n")
        log.write(process.stdout)

        log.write("\nSTANDARD ERROR:\n")
        log.write(process.stderr)

        log.write(f"\nEXIT CODE: {process.returncode}\n")

    primer_file = Path(str(output_prefix) + "_std_primers.fasta")

    primer_out = Path(str(output_prefix) + "_std_primer_out.txt")

    primers = []

    if primer_file.exists():

        with open(primer_file) as f:
            primers = [
                line.strip()
                for line in f
                if line.startswith(">")]

    #Store results
    results.append({
        "Sample": sample,
        "Primers": ", ".join(primers),
        "Number_of_primers": len(primers),
        "Status": (
            "Success" if process.returncode == 0
            else "Error"
        ),
        "Primer_file": str(primer_file),
        "Proportion_file": str(primer_out)})

    print(f"Detected primers: {primers}")
    print(f"Exit code: {process.returncode}")


#4)Create a dataframe to store global results. 
df = pd.DataFrame(results)

#Save individual sample results
df.to_csv(
    pimento_output / "all_results.csv",
    index = False)


#5)Create statistics from results. 
primer_counts = Counter()

for primers in df["Primers"]:

    for primer in primers.split(", "):
        if primer:
            primer_counts[primer] += 1

stats = pd.DataFrame(
    primer_counts.items(),
    columns=["Primer", "Number_of_samples"])

if not stats.empty:

    stats["Percentage"] = (
        stats["Number_of_samples"]
        / len(fastq_files) * 100)

    stats = stats.sort_values(
        "Number_of_samples",
        ascending = False)


#6)Generate and save a text report. 
report_file = pimento_output / "Summary.txt"

with open(report_file, "w") as f:

    f.write("PIMENTO ANALYSIS SUMMARY\n")
    f.write("=" * 40 + "\n\n")

    f.write(f"Total FASTQ files: {len(fastq_files)}\n")

    f.write(
        f"Successful analyses: "
        f"{(df['Status'] == 'Success').sum()}\n")

    f.write(
        f"Failed analyses: "
        f"{(df['Status'] == 'Error').sum()}\n\n")

    f.write("PRIMER FREQUENCIES\n")
    f.write("-" * 40 + "\n")

    if not stats.empty:
        f.write(stats.to_string(index = False))
    else:
        f.write("No primers detected.")

    f.write("\n\nSAMPLE RESULTS\n")
    f.write("-" * 40 + "\n")

    f.write(df.to_string(index = False))


#7)Create a visual graph. 
if not stats.empty:

    plt.figure(figsize=(12, 8))

    plt.bar(
        stats["Primer"],
        stats["Number_of_samples"],
        color="steelblue")

    plt.xlabel("Primer")
    plt.ylabel("Number of samples")
    plt.title("PIMENTO analysis result: Primer frequency")

    plt.xticks(rotation = 45, ha = "right")

    plt.tight_layout()

    plt.savefig(
        pimento_output / "Primer_statistics.png",
        dpi = 300)

    plt.show()

print("\nPimento primer inference analysis finished!")
print(f"Results saved in: {pimento_output}")