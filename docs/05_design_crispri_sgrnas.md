```python
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction
import pandas as pd
```
## 1. Load the 451-bp MALAT1 promoter sequence (-100 to +350 relative to TSS)
```python
record = SeqIO.read("data/MALAT1_promoter.fa", "fasta")
plus_seq = record.seq.upper()
```

### TODO 1: Get the reverse complement of `plus_seq` for scanning the minus (-) strand
```python
minus_seq = record.seq.reverse_complement().upper()

# Optimal CRISPRi window: -50 bp to +300 bp relative to TSS
# Since index 100 in our 451-bp sequence is TSS (+1):
#   -50 bp = index 50
#   +300 bp = index 400
tss_index = 100
candidates = []
```
## 2. Scan BOTH strands for 23-nt windows ending in NGG (20-nt spacer + 3-nt PAM)
```python
for strand, seq in [("+", plus_seq), ("-", minus_seq)]:
    for i in range(len(seq) - 23 + 1):
        window = seq[i : i + 23]
        spacer = window[:20]  # First 20 nt (protospacer)
        pam = window[20:23]   # Last 3 nt (NGG)

        # Check if PAM ends with "GG"
        if pam[1:3] == "GG":
            # Convert 0-based index `i` to TSS-relative position
            if strand == "+":
                pam_pos_rel_tss = (i + 20) - tss_index + 1
            else:
                # On the minus strand, index `i` maps back to `(len(seq) - 1 - i)` on plus strand
                plus_equiv_pam = (len(seq) - 1) - (i + 20)
                pam_pos_rel_tss = plus_equiv_pam - tss_index + 1

            # Keep only guides inside the optimal CRISPRi window (-50 to +300 bp)
            if -50 <= pam_pos_rel_tss <= 300:
                candidates.append({
                    "strand": strand,
                    "pam_tss_offset": pam_pos_rel_tss,
                    # TODO 2: Convert `spacer` and `pam` to plain strings using str(...)
                    "spacer_seq": str(spacer),
                    "pam": str(pam),
                })


df = pd.DataFrame(candidates)
print(f"Total NGG guides found in [-50, +300] TSS window: {len(df)}")
```
- If you use an outer loop like `for strand, seq in [("+", plus_seq), ("-", minus_seq)]:`, Python runs sequentially: it finishes every window on the + strand first, and only then moves on to the - strand.

- Putting one for loop inside another is called a nested loop—it's just like a clock where the minute hand (i) completes a full 60-tick circle before the hour hand (strand) advances by one step.

### How Python Reads That Nested Structure

- Indentation (the 4 spaces) tells Python which loop owns which lines of code:
- 1. Outer Loop (for strand, seq in ...):
	- Runs only twice total (strand = "+" on turn 1, strand = "-" on turn 2).
	- Everything indented underneath it belongs to this outer loop.
- 2. Inner Loop (for i in range(...)):
	- Indented 4 spaces inside the outer loop, so it runs from start to finish every single time the outer loop takes one step.
	- For strand = "+", i counts all the way from 0 to 428.
	- Only after i reaches 428 does Python bounce back up to the outer loop, grab ("-", minus_seq), and reset i back to 0 to count to 428 all over again.

## Finding the PAM (if pam[1:3] == "GG":)
- `window` is 23 nucleotides long (indices 0 through 22).
- `window[:20]` grabs indices 0–19 (the 20-nt spacer).
- `window[20:23]` grabs indices 20, 21, 22 (the 3-nt NGG PAM, where index 20 is N and indices 21–22 are GG).
- Inside the 3-letter pam slice, `pam[0]` is `N` and `pam[1:3]` grabs the last two letters (GG).

## Plus (+) Strand Coordinate Math

- `i + 20` is the 0-based index of the `N` in `NGG` on the forward strand.
- Subtracting `tss_index` (100) and adding 1 `((i + 20) - 100 + 1)` gives its position relative to the TSS (for example, `i + 20 = 149 \(\rightarrow \) 149 - 100 + 1 = +50`).
-Usually in python bioinformatic pipelines, you +1 or don't. Just stay consistent across your script.

## Minus (-) Strand Coordinate Math

- Because `minus_seq` is the reverse complement of `plus_seq`, index 0 of minus_seq corresponds to the very last base of plus_seq (index len(seq) - 1, or 450).
- Therefore, index i + 20 on minus_seq flips back onto plus_seq at (len(seq) - 1) - (i + 20), and then - tss_index + 1 converts that forward-strand index into the exact same TSS-relative coordinate system.

## Window Gate (if -50 <= pam_pos_rel_tss <= 300:)

- Keeps only guides whose PAM lands between 50 bp upstream (-50) and 300 bp downstream (+300) of the MALAT1 TSS—the optimal window for dCas9-KRAB steric blocking—and appends each match directly into candidates.

## 3. Calculate GC content (%) for each 20-nt spacer
### TODO 3: Complete the lambda expression to compute rounded GC% (just like Script 02!)
```python
df["gc_percent"] = df["spacer_seq"].apply(lambda seq: round(gc_fraction(seq) * 100, 1))
```
- The `df` dataframe varible was made earlier from your `candidates` varible.
- Think of python's df["spacer_seq"] as R's df$spacer_seq, a different way of subsetting.

## 4. Flag Pol III terminator ("TTTT") and G-quadruplex ("GGGG") motifs
```python
df["has_bad_motif"] = df["spacer_seq"].apply(
    lambda seq: ("TTTT" in seq) or ("GGGG" in seq)
)
```
- This line scans every 20-nt spacer in `df["spacer_seq"]` and creates a new boolean (True/False) column called `"has_bad_motif"` that flags guides containing either a `"TTTT" or "GGGG" run`.

## 5. Filter for high-activity CRISPRi guides (40% - 70% GC, no TTTT/GGGG)

- This block filters your raw CRISPRi guide table (df) down to high-activity candidates (vetted_df), ranks them by distance from the +50 bp TSS sweet spot.

```python
# Rank by proximity to the peak CRISPRi activity sweet spot (+25 to +75 bp downstream of TSS)
vetted_df = df[
    (df["gc_percent"] >= 40.0)
    & (df["gc_percent"] <= 70.0)
    & (~df["has_bad_motif"])
].copy()
```
- `df[ ... ]` (Boolean Indexing): Keeps only rows where all three conditions inside the brackets evaluate to True.
- `(df["gc_percent"] >= 40.0) & (df["gc_percent"] <= 70.0)`: Requires GC content between 40% and 70% (& means "AND" for pandas columns; each condition must be wrapped in parentheses).
- `(~df["has_bad_motif"])`: The tilde (~) flips True/False (like ! in R), keeping only guides where has_bad_motif is False (no "TTTT" or "GGGG").
- `.copy()`: Creates an independent copy of the filtered table so adding new columns later doesn't trigger pandas' SettingWithCopyWarning.

```python
vetted_df["dist_from_sweetspot"] = (vetted_df["pam_tss_offset"] - 50).abs()
vetted_df = vetted_df.sort_values(by="dist_from_sweetspot").reset_index(drop=True)
```
- `(vetted_df["pam_tss_offset"] - 50).abs()`: Calculates the absolute distance (in base pairs) between each guide's PAM position and +50 bp downstream of the TSS (the peak steric-blocking window for dCas9-KRAB). For example, both +45 and +55 get a distance of 5.
- `.sort_values(by="dist_from_sweetspot")`: Sorts rows from smallest distance (0, right at +50) to largest.
- `.reset_index(drop=True)`: Re-numbers the row indices cleanly as 0, 1, 2, ... after sorting (drop=True discards the old scrambled index numbers instead of adding them as a new column).

```python
print(f"Vetted CRISPRi sgRNAs passing GC & motif filters: {len(vetted_df)}")
print("\nTop 10 CRISPRi sgRNA candidates near the +50 bp TSS sweet spot:")
print(vetted_df[["strand", "pam_tss_offset", "spacer_seq", "pam", "gc_percent"]].head(10))

vetted_df.to_csv("results/05_crispri_sgrnas.csv", index=False)
print("\nSaved CRISPRi sgRNAs to results/05_crispri_sgrnas.csv")
```
- `len(vetted_df)`: Counts how many rows (guides) survived your filters.
- `vetted_df[[...]].head(10)`: Displays only the 5 specified columns for the top 10 rows in your terminal.
- `.to_csv(..., index=False)`: Writes the DataFrame to a CSV file without writing the 0, 1, 2... pandas row index as an extra unnamed column.

# 6. Assign unique guide IDs and export FASTA for Bowtie off-target screening
- This block assigns each guide a unique ID, and exports both a CSV table and a FASTA file for Bowtie off-target screening.
```python
vetted_df["guide_id"] = [
    f"guide_{i}_{row['strand']}_{row['pam_tss_offset']}"
    for i, row in vetted_df.iterrows()
]
vetted_df.to_csv("results/05_crispri_sgrnas.csv", index=False)
```
- for i, row in vetted_df.iterrows(): Loops through vetted_df row by row, giving you the row number (i) and the row's column values (row).
- f"guide_{i}_{row['strand']}_{row['pam_tss_offset']}": Builds a self-descriptive ID string for each guide—for example, guide_0_+_48 (rank 0, + strand, PAM at +48 bp).
- Second .to_csv(...): Overwrites results/05_crispri_sgrnas.csv so the saved file now includes the new guide_id column (which you will need in Script 06 to merge Bowtie results back onto this table).

```python
with open("results/05_crispri_candidates.fa", "w") as f:
    for _, row in vetted_df.iterrows():
        f.write(f">{row['guide_id']}\n{row['spacer_seq']}\n")

print("Exported FASTA to results/05_crispri_candidates.fa")
```
- with open(..., "w") as f:: Opens results/05_crispri_candidates.fa in write mode ("w") and automatically closes the file when the block finishes.
- for _, row in vetted_df.iterrows():: Loops over every row; the underscore _ is a Python convention meaning "I don't need the row index variable here, just row."
- f.write(f">{row['guide_id']}\n{row['spacer_seq']}\n"): Writes standard 2-line FASTA records (>header on line 1, 20-nt sequence on line 2) so Bowtie can align them in Script 06: