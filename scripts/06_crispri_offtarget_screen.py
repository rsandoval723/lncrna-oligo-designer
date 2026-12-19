import subprocess
import pandas as pd

# 1. Input and output file paths
fasta_in = "results/05_crispri_candidates.fa"
index_prefix = "data/bowtie_idx/gencode_v47"
sam_out = "results/06_crispri_alignments.sam"
csv_in = "results/05_crispri_sgrnas.csv"
csv_out = "results/06_crispri_sgrnas_ranked.csv"

# 2. Run Bowtie (-v 2: up to 2 mismatches; -a: report all hits; -S: SAM format)
cmd = [
    "bowtie",
    "-f",
    "-v", "2",
    "-a",
    "-S",
    "-x", index_prefix,
    fasta_in,
    sam_out,
]

print("Running Bowtie off-target alignment against GENCODE v47...")
subprocess.run(cmd, check=True)

# 3. Parse SAM file line by line to count distal off-targets per guide
offtargets = {}

with open(sam_out, "r") as sam:
    for line in sam:
        if line.startswith("@"):
            continue  # Skip SAM header lines

        fields = line.strip().split("\t")
        guide_id = fields[0]
        flag = int(fields[1])
        ref_name = fields[2]

        # Skip unmapped reads (bitwise flag 4)
        if flag & 4:
            continue

        # Skip on-target MALAT1 and overlapping antisense locus transcript (ENSG00000270117)
        if "MALAT1" in ref_name or "ENSG00000270117" in ref_name:
            continue

        # Extract mismatch count from the NM:i:<count> optional SAM tag
        mismatches = 0
        for tag in fields[11:]:
            if tag.startswith("NM:i:"):
                mismatches = int(tag.split(":")[2])
                break

        # Initialize scorecard on first hit, then tally by mismatch tier
        if guide_id not in offtargets:
            offtargets[guide_id] = {"ot_0mm": 0, "ot_1mm": 0, "ot_2mm": 0}

        if mismatches == 0:
            offtargets[guide_id]["ot_0mm"] += 1
        elif mismatches == 1:
            offtargets[guide_id]["ot_1mm"] += 1
        elif mismatches == 2:
            offtargets[guide_id]["ot_2mm"] += 1

# 4. Merge off-target counts back onto vetted sgRNA table
df = pd.read_csv(csv_in)
ot_df = pd.DataFrame.from_dict(offtargets, orient="index").reset_index()

if not ot_df.empty:
    ot_df = ot_df.rename(columns={"index": "guide_id"})
    df_ranked = pd.merge(df, ot_df, on="guide_id", how="left")
else:
    df_ranked = df.copy()
    for col in ["ot_0mm", "ot_1mm", "ot_2mm"]:
        df_ranked[col] = 0

for col in ["ot_0mm", "ot_1mm", "ot_2mm"]:
    df_ranked[col] = df_ranked[col].fillna(0).astype(int)

# 5. Rank by fewest off-targets (0mm -> 1mm -> 2mm), then proximity to +50 bp sweet spot
df_ranked = df_ranked.sort_values(
    by=["ot_0mm", "ot_1mm", "ot_2mm", "dist_from_sweetspot"]
).reset_index(drop=True)

df_ranked.to_csv(csv_out, index=False)

print(f"\nDone! Ranked CRISPRi sgRNAs saved to {csv_out}")
cols_to_show = [
    "guide_id", "strand", "pam_tss_offset", "gc_percent",
    "ot_0mm", "ot_1mm", "ot_2mm",
]
print(df_ranked[cols_to_show].head(10))
