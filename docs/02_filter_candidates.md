```python
import pandas as pd
from Bio.SeqUtils import MeltingTemp as mt, gc_fraction
```

## 1. Load the tiled candidates from Step 1
```python
df = pd.read_csv("results/01_raw_candidates.csv")
print(f"Loaded {len(df)} raw candidates")
```
## 2. Calculate GC content (%) for each ASO sequence
### gc_fraction() returns a decimal (e.g., 0.55), so multiply by 100
```python
df["gc_percent"] = df["aso_seq"].apply(lambda seq: round(gc_fraction(seq) * 100, 1))
```
- In pandas, a single column (df["aso_seq"]) is a 1D list-like object called a Series. When you call df["aso_seq"].apply(...), pandas steps down that column from top to bottom:
    1. Row 0: Grabs "GTCTCGGGCTGCAGGCTGCG" → runs gc_fraction(...) * 100 → gets 70.0.
    2. Row 1: Grabs "AGTCTCGGGCTGCAGGCTGC" → runs gc_fraction(...) * 100 → gets 65.0.
    3. ...through Row 8,759: Repeats for every single value in that column.
    4. Outputs a new column: Collects all 8,760 resulting numbers in exact row order and stores them in your brand-new df["gc_percent"] column.

- `pd.read_csv(...)`: Reads your CSV back into a pandas DataFrame (similar to read.csv() in R).
- `.apply()` belongs to a pandas column (df["aso_seq"]).
    1. Its only job is to loop down that column from row 0 to row 8,759, grab one cell value at a time, hand that value to whatever function is inside .apply(...), and collect the answers into a brand-new column.
- `lambda(...)` lets you write a mini-function in one inline expression without naming it.
• `seq` The temporary input variable that receives one oligo string at a time from .apply() (for example, "GTCTCGGGCTGCAGGCTGCG").
• `:`: Separates the input parameter (`seq`) from the formula to run on it.
- `gc_fraction(seq)`: A Biopython function (imported from Bio.SeqUtils) that counts all G and C bases in seq and divides by the total sequence length.
- For "GTCTCGGGCTGCAGGCTGCG" (14 G/C bases out of 20), it returns the decimal 0.7.
- `* 100`: Multiplies that decimal by 100 to turn it into a standard percentage (0.7 * 100 → 70.0).
- `round(..., 1)`: Rounds the resulting percentage to 1 decimal place (so a value like 55.00000000000001 becomes a clean 55.0).
- Unlike a def function, `lambda(...)` automatically returns the final result of that expression back to .apply().
- `mt.Tm_NN(seq, nn_table=mt.R_DNA_NN1)`: Uses nearest-neighbor thermodynamics specifically parameterized for RNA–DNA hybrids (how an ASO binds target lncRNA), rather than standard DNA–DNA PCR primers.
- `~df["has_homopolymer"]`: The tilde (~) means NOT in pandas boolean filtering (just like ! in R).

## 3. Calculate RNA/DNA heteroduplex melting temperature (Tm in °C)
```python
df["tm_celsius"] = df["aso_seq"].apply(
    lambda seq: round(mt.Tm_NN(seq, nn_table=mt.R_DNA_NN1), 1)
)
```
## 4. Flag problematic homopolymer runs (GGGG G-quadruplexes, AAAA, TTTT, CCCC)
```python
bad_motifs = ("GGGG", "CCCC", "AAAA", "TTTT")
df["has_homopolymer"] = df["aso_seq"].apply(
    lambda seq: any(motif in seq for motif in bad_motifs)
)
```
## 5. Filter for optimal ASO candidates (40% - 65% GC, no homopolymer runs)
```python
filtered_df = df[
    (df["gc_percent"] >= 40.0)
    & (df["gc_percent"] <= 65.0)
    & (~df["has_homopolymer"])
].copy()
```

- When you write a comparison like `df["gc_percent"] >= 40.0`, pandas checks every single row and creates a temporary True/False checklist (called a boolean Series):
- In pandas, you cannot use Python's regular English words (and, or, not) to combine columns—you must use bitwise symbols and wrap every condition in parentheses (...):
- Why parentheses (...) are required: Python evaluates `&` before` >=` or `<=`. Without parentheses around each condition, Python tries to compare 40.0 & df["gc_percent"] first and crashes with a TypeError.

- Why `.copy()` Sits at the End
- Without `.copy()`, filtered_df is just a "window" (a view) pointing back to the original 8,760-row df table.
- Adding `.copy()` creates a completely independent 3,137-row table so when you add new columns to `filtered_df` later, pandas doesn't warn you (SettingWithCopyWarning) about accidentally modifying df.

```python
print(f"Candidates passing GC & motif filters: {len(filtered_df)}")
```

## 6. Save filtered candidates
```python
filtered_df.to_csv("results/02_filtered_candidates.csv", index=False)
print("Saved filtered candidates to results/02_filtered_candidates.csv")
```