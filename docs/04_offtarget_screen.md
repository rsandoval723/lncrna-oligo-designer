```python
import time
from Bio.Blast import NCBIWWW, NCBIXML
import pandas as pd
```
## 1. Load ranked candidates from Step 3
```python
df = pd.read_csv("results/03_ranked_candidates.csv")
print(f"Loaded {len(df)} ranked candidates")
```

## 2. Pick top 10 non-overlapping candidates (spaced at least 50 nt apart)
- This block walks down your ranked ASO table from best to worst and picks the top 10 candidates that are spaced at least 50 nucleotides apart from one another.
```python
selected_rows = []
min_spacing = 50
for _, row in df.iterrows():
    # Keep candidate only if its start is >= 50 nt away from every already-picked candidate
    # Because Python reads nested expressions from the inside out, that single compressed line is just a shorthand way of running a mini-loop before the if statement makes its decision.
    if all(abs(row["start"] - picked["start"]) >= min_spacing for picked in selected_rows):
        selected_rows.append(row)
    if len(selected_rows) == 10:
        break
# Reading the Parentheses Layers from Innermost to Outermost
#1. Innermost (...)
	#abs( row["start"] - picked["start"] )	Subtracts the two start positions and takes the positive #distance first.
#2. Middle all(...)
	#... >= min_spacing for picked in selected_rows	Runs the for loop across selected_rows, tests >= 50 #on each distance, and feeds all those True/False results into all(...).
#3. Outermost if ...:
	#if <result of all(...)>:	Sees only the single final True or False answer that pops out of all##(...) and decides whether to run selected_rows.append(row).

top_df = pd.DataFrame(selected_rows).reset_index(drop=True)
print(f"\nSelected {len(top_df)} non-overlapping candidates for off-target BLAST:")
print(top_df[["start", "end", "aso_seq", "tm_celsius", "design_score"]])
```
- `selected_rows = []`: Creates an empty list to hold the winning rows as you pick them.
- `min_spacing = 50`: Sets the minimum distance (in nucleotides) required between the start positions of any two chosen ASOs so you don't pick 10 overlapping oligos from the exact same spot.

- `df.iterrows()`: Loops through df from top to bottom (which is already sorted from highest design_score to lowest), handing out two things on every pass: the row index number and the row's data.
- On Pass 1, `df.iterrows()` hands out: (371, <Series with start=747, end=766, ...>)
`for _, row in df.iterrows():`
    # `_` catches 371 (and ignores it)
    # `row` catches the Series so you can read row["start"]
- `_`(Underscore variable): A standard Python convention meaning "I don't need this variable." Because you don't care about the old row index number, assigning it to _ ignores it while row captures the actual candidate data.

- `abs(row["start"]` - picked["start"]) >= min_spacing: Measures the absolute distance (abs(...), so negative numbers become positive) between the current candidate's start and an already-picked candidate's start.
- row["start"]: The 1-based start position on MALAT1 of the new candidate you are currently inspecting (e.g., 748).
- picked["start"]: The start position of an already-chosen candidate sitting inside selected_rows (e.g., 747).
- `abs(...)` (Absolute Value): Strips off any negative sign so distance is always positive (abs(747 - 4453) becomes 3706 instead of -3706).
- `>= min_spacing`: Checks if that distance is at least 50 nucleotides (True or False).

- `all(...)`: Checks that the `>= 50` distance rule holds true against every single candidate already sitting inside `selected_rows` (not just the previous one). On the very first row, `selected_rows` is empty, so `all(...)` is automatically True and the #1 ranked oligo always gets picked.
- How it works
- 1. Before the loop starts: selected_rows is empty ([], length 0).
- 2. Winner #1 (start = 747) passes: selected_rows.append(row) puts it in slot 0 (length 1).
- 3. Winner #2 (start = 4453) passes: selected_rows.append(row) tacks it onto the end in slot 1 (length 2).
- 4. Overlapping candidate (start = 748) fails if all(...): Python skips selected_rows.append(row), leaving selected_rows untouched at length 2.

- `if len(selected_rows) == 10`: break: As soon as your basket reaches 10 winners, break immediately stops the for loop so Python doesn't waste time checking the remaining ~2,480 rows.

## 3. Build a single multi-FASTA string for all 10 candidates
```python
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
```

## 4. Add off-target results and save final vetted candidates
```python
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
```