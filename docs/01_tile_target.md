```python
import os
import pandas as pd
from Bio import SeqIO
```

### 1. Load the FASTA file (like reading a table in R)

```python
record = SeqIO.read("data/MALAT1.fa", "fasta")
seq = record.seq
window_size = 20


# Create an empty list to store each candidate dictionary (row)
candidates = []
```

### 2. Loop across every valid starting index i

```python
# In Python, range(N) generates numbers 0, 1, 2, ..., N-1
for i in range(len(seq) - window_size + 1):
    # TODO 1: Slice a 20-nt window from `seq` starting at index `i`
    target_seq = seq[i:i + window_size]

    # TODO 2: Get the reverse complement of `target_seq` using `.reverse_complement()`
    aso_seq = target_seq.reverse_complement()

    # Store this window's info as a dictionary (a key: value pair collection)
    row = {
        "start": i + 1,  # 1-based start coordinate for humans
        "end": i + window_size,
        # TODO 3: Convert `target_seq` to a plain string using str(...)
        "target_seq": str(target_seq),
        # TODO 4: Convert `aso_seq` to a plain string using str(...)
        "aso_seq": str(aso_seq),
    }

    # Append this row to our list (like rbind in R)
    candidates.append(row)
```
- This `for` loop steps `i` one base at a time from index `0` up to the last valid starting position where a full 20-nucleotide window still fits inside seq.
Here is how each piece of that line works:

- 1. `len(seq)`

- Measures the total number of nucleotides in your MALAT1 sequence.
- For example, if a sequence is 100 bases long, len(seq) is 100 (with valid indices 0 through 99).

- 2. `window_size + 1 (The Stopping Math)`

- Prevents your sliding window from running off the end of the sequence and producing short, incomplete oligos (like 19-mers or 1-mers).
- Using a small 10-base sequence with window_size = 4 makes the + 1 easy to see:
- Indices available: `0, 1, 2, 3, 4, 5, 6, 7, 8, 9`
- The last full 4-base slice is `seq[6:10]` (indices `6, 7, 8, 9`).
- Without `+ 1`: `10 - 4 = 6`. Because `range(6)` stops before `6` (`0` to `5`), you would miss that final seq[6:10] window!
- With `+ 1`: `10 - 4 + 1 = 7`. `range(7)` generates `0, 1, 2, 3, 4, 5, 6`, capturing every full window including the very last one.

- `range(7)` acts as an index generator that feeds the starting numbers 0 through 6 into i, one at a time, so your loop knows where to slice each of the 7 windows.
Think of `range()` as a counter that hands your `for` loop a checklist of starting positions:

How range() Drives the Loop Step-by-Step

- 1. Calculates the count: len(seq) - window_size + 1 evaluates to 10 - 4 + 1 = 7.
- 2. Generates the starting positions: range(7) produces the sequence of 7 integers: 0, 1, 2, 3, 4, 5, 6.
- 3. Feeds i one step at a time:
	• Pass 1: range() hands 0 to i → your code runs seq[0:4]
	• Pass 2: range() hands 1 to i → your code runs seq[1:5]
	• ...
	• Pass 7: range() hands 6 to i → your code runs seq[6:10]
- 4. Stops cleanly: Once 6 is used, range(7) has no more numbers left, so the for loop finishes without ever trying i = 7 (which would only grab 3 bases, seq[7:10]).

### Why Python Uses range() Here

- Instead of slicing the sequence directly, Python needs the numeric position (i) so you can:
- Slice a custom width (seq[i:i + window_size])
- Record the exact genomic/transcript coordinates (start = i, end = i + window_size) for each candidate ASO or gRNA in your output table.

- 3. `range(...)`

- Generates a sequence of integers starting at 0 and stopping right before the number inside the parentheses.
- On a 100-nt sequence with window_size = 20, range(100 - 20 + 1) produces 0, 1, 2, ..., 80 (giving 81 total 20-nt windows).

- 4. for i in ...:

- Loops through that number sequence one integer at a time, temporarily storing the current position in i so the indented code underneath (target_seq = seq[i:i + window_size]) runs once for every window.

### 3. Print summary results
```python
print(f"Transcript ID: {record.id}")
print(f"Total 20-nt windows tiled: {len(candidates)}")
print("\nFirst 5 candidates:")

# Slice the first 5 items from our list using [:5]
for item in candidates[:5]:
  print(item)
```
- Putting `f` right before the opening quote creates a formatted string literal (f-string), which tells Python to evaluate any code or variables inside {curly braces} and insert their values directly into the text.

```python
os.makedirs("results", exist_ok=True)
df = pd.DataFrame(candidates)
df.to_csv("results/01_raw_candidates.csv", index=False)
print(f"Saved {len(df)} candidates to results/01_raw_candidates.csv")
```