```python
from Bio import SeqIO
from Bio.Seq import Seq
import pandas as pd
```

## 1. Load filtered candidates from Step 2 and full MALAT1 sequence
```python
df = pd.read_csv("results/02_filtered_candidates.csv")
record = SeqIO.read("data/MALAT1.fa", "fasta")
full_seq = str(record.seq).upper()
print(f"Loaded {len(df)} filtered candidates for structure & duplex scoring")
```
- `record.seq(...)`: Extracts the raw Biopython Seq object.
- `str(...)`: Converts it into a standard Python string so slicing and .count("G") run quickly.
- `.upper()`: Converts every nucleotide to uppercase (A, T, C, G), guaranteeing that any lowercase soft-masked bases in a FASTA file won't be missed when counting "G" and "C"

## 2. Check ASO self-complementarity (stem-loop / self-dimer risk)
### Counts the longest contiguous complementary stretch between the ASO and its reverse complement
```python
def max_self_complementary_run(aso_str):
    rc_str = str(Seq(aso_str).reverse_complement())
    max_run = 0
    # Slide the reverse complement across the ASO to detect internal base-pairing
    for shift in range(-len(aso_str) + 4, len(aso_str) - 3):
        current_run = 0
        for i in range(len(aso_str)):
            j = i + shift
            if 0 <= j < len(rc_str):
                if aso_str[i] == rc_str[j]:
                    current_run += 1
                    if current_run > max_run:
                        max_run = current_run
                else:
                    current_run = 0
    return max_run


df["max_self_pair"] = df["aso_seq"].apply(max_self_complementary_run)
```
- `def max_self_complementary_run(aso_str)`: — Defines a reusable named function that accepts one ASO string `(aso_str)`.
- `rc_str = str(Seq(aso_str).reverse_complement())` — Converts aso_str into a Biopython Seq, computes its antiparallel reverse complement, and turns it back into a plain string so you can index individual letters.
- `max_run = 0` — Creates a tracker for the longest uninterrupted streak of base pairs found across all possible alignments.

- `max_run = 0` creates a variable named max_run and sets its starting value to zero so your function has a "scoreboard" to record the longest streak of matching bases it finds.

- Why It Starts at 0 Before the Loop
- Before the loop runs: You haven't checked any alignments yet, so the longest match streak seen so far is 0.
- Inside the loop (current_run vs. max_run):
- `current_run` counts how many matching bases are happening right now in the current stretch (and resets back to 0 every time a mismatch happens).
- `max_run` remembers the all-time highest number `current_run` ever reached across every shift and every base position.
- At the end (`return max_run`): Once all shifts finish, max_run holds the single worst-case self-folding streak for that ASO (for example, 4 for your top candidates).
(Think of current_run as your current streak of consecutive PCR reactions working, and max_run as your personal record written on the whiteboard—even if your current streak breaks back to 0, max_run keeps your highest score.)

- `for shift in range(-len(aso_str) + 4, len(aso_str) - 3):` — Slides rc_str left and right across aso_str by shift positions. For a 20-mer (len = 20), range(-16, 17) tests shifts from -16 to +16, skipping tiny 1–3 base overlaps at the far tips since fewer than 4 contiguous base pairs won't form a stable hairpin.
- `current_run = 0` — Resets the active match streak to 0 at the start of each new shift offset.

- for i in range(len(aso_str)): — Steps through every index i (0 to 19) of the original ASO.
- j = i + shift — Calculates the partner index j on the shifted rc_str sitting directly across from i.
- if 0 <= j < len(rc_str): — Guardrail check ensuring j is actually inside rc_str (0 to 19) and hasn't slid off either end.
- if aso_str[i] == rc_str[j]: — Because rc_str is already reverse-complemented, identical letters (A == A, G == G) mean the original bases are complementary and antiparallel.
	• current_run += 1 — Extends the current contiguous base-pair streak by 1.
	• if current_run > max_run: max_run = current_run — Updates the all-time high score whenever the current streak beats the previous record.
• else: current_run = 0 — Resets the streak back to 0 as soon as a mismatch breaks the stem.


## 3. Score local target RNA accessibility (60-nt flanking window GC%)
### Lower flanking GC% around the 20-nt binding site correlates with looser local RNA foldin
```python
def local_flanking_gc(row, flank=20):
    start_idx = max(0, int(row["start"]) - 1 - flank)
    end_idx = min(len(full_seq), int(row["end"]) + flank)
    region = full_seq[start_idx:end_idx]
    gc_count = region.count("G") + region.count("C")
    return round((gc_count / len(region)) * 100, 1)


df["flanking_gc_percent"] = df.apply(local_flanking_gc, axis=1)
```
## 4. Filter out oligos with strong self-folding (>= 6 contiguous self-pairs)
### and tight flanking stems (> 60% flanking GC)
```python
accessible_df = df[
    (df["max_self_pair"] <= 5) & (df["flanking_gc_percent"] <= 60.0)
].copy()
```
## 5. Rank candidates by high RNA-DNA duplex stability (tm_celsius) and open flanking RNA
```python
accessible_df["design_score"] = (
    accessible_df["tm_celsius"] - (0.5 * accessible_df["flanking_gc_percent"])
).round(2)

accessible_df = accessible_df.sort_values(by="design_score", ascending=False)

print(f"Candidates passing structure & self-folding filters: {len(accessible_df)}")
print("\nTop 5 ranked MALAT1 ASO candidates:")
print(
    accessible_df[[
        "start",
        "end",
        "aso_seq",
        "gc_percent",
        "tm_celsius",
        "max_self_pair",
        "flanking_gc_percent",
        "design_score",
    ]].head(5)
)
```
## 6. Save ranked candidates
```python
accessible_df.to_csv("results/03_ranked_candidates.csv", index=False)
print("\nSaved ranked candidates to results/03_ranked_candidates.csv")
```