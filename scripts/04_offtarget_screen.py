import time
from Bio.Blast import NCBIWWW, NCBIXML
import pandas as pd

## 1. Load ranked candidates from Step 3
df = pd.read_csv("results/03_ranked_candidates.csv")
print(f"Loaded {len(df)} ranked candidates")

## 2. Pick top 10 non-overlapping candidates (spaced at least 50 nt apart)
selected_rows = []
min_spacing = 50

for _, row in df.iterrows():
    # Keep candidate only if its start is >= 50 nt away from every already-picked candidate
    if all(abs(row["start"] - picked["start"]) >= min_spacing for picked in selected_rows):
        selected_rows.append(row)
    if len(selected_rows) == 10:
        break

top_df = pd.DataFrame(selected_rows).reset_index(drop=True)
print(f"\nSelected {len(top_df)} non-overlapping candidates for off-target BLAST:")
print(top_df[["start", "end", "aso_seq", "tm_celsius", "design_score"]])

## 3. Build a single multi-FASTA string for all 10 candidates
fasta_queries = "\n".join(
    f">cand_{idx}_pos_{row['start']}_{row['end']}\n{row['target_seq']}"
    for idx, row in top_df.iterrows()
)

print("\nSubmitting all 10 candidates in ONE batch to NCBI BLAST (task='blastn-short')...")
result_handle = NCBIWWW.qblast(
    program="blastn",
    database="refseq_rna",
    sequence=fasta_queries,
    entrez_query="txid9606[ORGN]",
    megablast=False,
    word_size=7,
    expect=10.0,
    hitlist_size=20,
)

blast_records = list(NCBIXML.parse(result_handle))
result_handle.close()

offtarget_counts = []
top_offtarget_hits = []

for blast_record in blast_records:
    offtargets = []
    for alignment in blast_record.alignments:
        title = alignment.title
        if "MALAT1" in title.upper() or "NR_002819" in title.upper():
            continue
        for hsp in alignment.hsps:
            if hsp.identities >= 17:
                clean_name = title.split("|")[-1].strip()[:60]
                offtargets.append(f"{clean_name} ({hsp.identities}/20)")
                break
    offtarget_counts.append(len(offtargets))
    top_offtarget_hits.append("; ".join(offtargets[:3]) if offtargets else "None")

## 4. Add off-target results and save final vetted candidates
top_df["offtarget_hits_17plus"] = offtarget_counts
top_df["top_offtarget_transcripts"] = top_offtarget_hits

final_df = top_df.sort_values(
    by=["offtarget_hits_17plus", "design_score"], ascending=[True, False]
)

print("\nFinal Off-Target Screened MALAT1 ASO Candidates:")
print(
    final_df[[
        "start",
        "end",
        "aso_seq",
        "tm_celsius",
        "design_score",
        "offtarget_hits_17plus",
        "top_offtarget_transcripts",
    ]]
)

final_df.to_csv("results/04_final_vetted_asos.csv", index=False)
print("\nSaved final vetted ASOs to results/04_final_vetted_asos.csv")