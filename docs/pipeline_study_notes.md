```markdown
# Technical Study Notes: `lncrna-oligo-designer`

## 1. Biopython Sequence Objects (`01_tile_target.py`)
* **`SeqIO.read(path, "fasta")`**: Loads a single-entry FASTA file into a `SeqRecord` container (`record.id`, `record.seq`).
* **Sliding-window math**: `range(len(seq) - window_size + 1)` stops at the last valid starting index so every window has full length (`8,779 - 20 + 1 = 8,760` windows).
* **0-based vs. 1-based coordinates**: Python slicing `seq[i:i + window_size]` is 0-based and stop-exclusive; 1-based human coordinates are `start = i + 1` and `end = i + window_size`.
* **`.reverse_complement()`**: Method on a `Seq` object returning the antiparallel 5'→3' ASO sequence; wrap in `str(...)` before saving to `pandas`.

## 2. `pandas` Columns, `lambda`, & Boolean Filtering (`02_filter_candidates.py`)
* **`.apply(lambda seq: ...)`**: Walks down a single column cell-by-cell, passing each value into an anonymous one-line function whose result is automatically returned.
* **RNA–DNA Nearest-Neighbor $T_m$**: `mt.Tm_NN(seq, nn_table=mt.R_DNA_NN1)` models RNA–DNA heteroduplex stability rather than DNA–DNA PCR primers.
* **Boolean row filtering**: Combine column conditions using `&` (AND), `|` (OR), and `~` (NOT), wrapping each condition in parentheses `(...)`, and end with `.copy()` to create an independent DataFrame.

## 3. Row-Wise Functions & Sorting (`03_structure_accessibility.py`)
* **`df.apply(func, axis=1)`**: Passes one entire row at a time (`axis=1`) rather than a single column (`axis=0`), allowing access to multiple columns (`row["start"]`, `row["end"]`).
* **Composite ranking (`design_score`)**: `tm_celsius - (0.5 * flanking_gc_percent)` rewards strong duplex affinity while penalizing GC-dense flanking regions prone to tight secondary structure.
* **`.sort_values(by="design_score", ascending=False)`**: Ranks candidates from highest score to lowest.

## 4. Non-Overlapping Selection & Batch BLAST (`04_offtarget_screen.py`)
* **`for _, row in df.iterrows():`**: Iterates row-by-row over `(index, Series)` pairs; `_` discards the row index label.
* **Spacing check**: `all(abs(row["start"] - picked["start"]) >= 50 for picked in selected_rows)` evaluates inside-out to ensure every new pick is $\ge 50$ nt away from all previously selected leads.
* **Batch `NCBIWWW.qblast()`**: Submitting a multi-FASTA string (`>header\nsequence`) screens all 10 candidates in one API call and parses results with `NCBIXML.parse()`.


