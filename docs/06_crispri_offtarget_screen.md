```python
import subprocess
import pandas as pd
```
- `import subprocess`: Python's built-in module for launching external command-line tools (like bowtie) from inside a Python script.


```python
fasta_in = "results/05_crispri_candidates.fa"
index_prefix = "data/bowtie_idx/gencode_v47"
sam_out = "results/06_crispri_alignments.sam"
csv_in = "results/05_crispri_sgrnas.csv"
csv_out = "results/06_crispri_sgrnas_ranked.csv"
```
- Path variables: Keeps all input and output filenames in one spot at the top so you can easily swap them later.

## Running Bowtie via subprocess.run()
```python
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
```
- `cmd = [...]`: Builds the exact terminal command as a list of strings (which prevents spacing or quoting bugs in the shell).
- Bowtie flags:
	- `-f`: Tells Bowtie the input file is FASTA (not FASTQ).
	- `-v` `2`: Allows up to 2 mismatches across the entire 20-nt read (-v mode ignores base quality scores and does ungapped end-to-end matching).
	- `-a`: Reports all valid alignments in the transcriptome rather than stopping at the first hit.
	- `-S`: Writes output in standard SAM format.
	- `-x`: Points to your pre-built gencode_v47 index prefix.
- `subprocess.run(cmd, check=True)`: Executes Bowtie and waits for it to finish; check=True immediately stops Python with an error if Bowtie fails.

## Parsing the SAM File (offtargets Dictionary)
```python
offtargets = {}

with open(sam_out, "r") as sam:
    for line in sam:
        if line.startswith("@"):
            continue

        fields = line.strip().split("\t")
        guide_id = fields[0]
        flag = int(fields[1])
        ref_name = fields[2]
```
- `with open(sam_out, "r") as sam`: Safely opens your SAM alignment file in read-only mode, names the open file connection `sam` so you can read through it line by line, and guarantees Python closes the file automatically when you're done.
    - `open(sam_out, "r")`: Opens the file stored in the variable sam_out ("results/06_crispri_alignments.sam"). The `"r"` stands for read mode (as opposed to `"w"` for write mode, which we used earlier to create your FASTA file).
    - `as sam:`: Assigns that open file stream to a temporary variable named sam so the very next line (for line in sam:) can read one line at a time without loading the whole file into memory at once.
    - `with ...:` (Context Manager): Acts like an automatic safety net. As soon as the indented block underneath with finishes—or even if an error happens halfway through—Python automatically closes the file so it doesn't stay locked or leak memory.
    - Think of it like opening a book on your desk:
        - `with open(sam_out, "r") as sam:`: takes the book off the shelf, opens the cover to page 1, and lets you call it sam (while promising to close the book and put it back when you're finished).
        - `for line in sam:` (the indented line underneath) is what actually reads the sentences on the page, one line at a time.
- `continue` tells Python to immediately stop processing the current row, skip the rest of the loop body underneath it, and jump straight back up to the top of `for line in sam:` to grab the next line.
- `offtargets = {}`: Initializes an empty dictionary to tally mismatch counts per guide (e.g., {"guide_0_-_53": {"ot_0mm": 0, "ot_1mm": 1, "ot_2mm": 0}}).
- `if line.startswith("@"): continue`: Skips SAM header lines (@HD, @SQ, @PG) so you only parse actual alignment rows.
- `fields = line.strip().split("\t")`: Splits each tab-delimited SAM row into a list of columns:
	- `fields[0] (QNAME): Your guide_id`.
	- `fields[1] (FLAG)`: SAM bitwise alignment flag (0 = forward, 16 = reverse complement, 4 = unmapped).
	- `fields[2] (RNAME)`: The GENCODE transcript header it aligned to.

## Filtering Out Unmapped & On-Target Locus Hits
```python
        if flag & 4:
            continue
        # Remember the coin analogy. Think of `flag` as a receipt total. Think of `4` as $4. `if flag & 4` is asking: "is the receipt total of $16 (for example) include a $4? 
        # If flag is 16 → made from a $16 coin (no $4 coin) → 16 & 4 says 0 (No, it mapped!)
        # If flag is 0 → no coins at all (no $4 coin) → 0 & 4 says 0 (No, it mapped!)
        # If flag is 4 → made from a $4 coin → 4 & 4 says 4 (Yes, skip it!)
        # If flag is 5 ($4 + $1) → includes a $4 coin → 5 & 4 says 4 (Yes, skip it!)
        
        # Skip MALAT1 and its antisense locus transcript (ENSG00000270117)
        if "MALAT1" in ref_name or "ENSG00000270117" in ref_name:
            continue
```
- `if flag & 4:`: Uses a bitwise AND to check if bit 4 ("read unmapped") is turned on; if so, continue skips straight to the next line.
- `if "MALAT1" in ref_name or "ENSG00000270117" in ref_name:`: Ignores alignments to MALAT1 itself (ENSG00000251562) and its overlapping antisense promoter transcript (ENSG00000270117) so they aren't counted as distal off-targets.

## Reading the NM:i: Mismatch Tag
```python
        mismatches = 0
        for tag in fields[11:]:
            if tag.startswith("NM:i:"):
                mismatches = int(tag.split(":")[2])
                break
```
- `for tag in fields[11:]:`: Columns 0–10 in a SAM file are fixed mandatory fields; everything from column 11 onward (fields[11:]) is an optional TAG:TYPE:VALUE metadata field (like XA:i:0, MD:Z:20, NM:i:1).
- `tag.startswith("NM:i:")`: Finds the edit distance tag (NM = Number of Mismatches, i = integer).
- `int(tag.split(":")[2])`: Splits "NM:i:2" on : into ["NM", "i", "2"], grabs index 2 ("2"), converts it to integer 2, and `break` stops scanning tags on that row.

## Tallying 0mm, 1mm, and 2mm Counts
```python
        if guide_id not in offtargets:
            offtargets[guide_id] = {"ot_0mm": 0, "ot_1mm": 0, "ot_2mm": 0}

        if mismatches == 0:
            offtargets[guide_id]["ot_0mm"] += 1
        elif mismatches == 1:
            offtargets[guide_id]["ot_1mm"] += 1
        elif mismatches == 2:
            offtargets[guide_id]["ot_2mm"] += 1
```
- First-seen initialization: The first time a `guide_id` has a distal off-target hit, Python creates a sub-dictionary initialized to zeros.
- Incrementing `(+= 1)`: Adds 1 to the matching mismatch bucket (`ot_0mm`, `ot_1mm`, or `ot_2mm`).

```python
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

df_ranked = df_ranked.sort_values(
    by=["ot_0mm", "ot_1mm", "ot_2mm", "dist_from_sweetspot"]
).reset_index(drop=True)
```
- `pd.DataFrame.from_dict(offtargets, orient="index")`: Converts your nested dictionary into a DataFrame where each guide_id becomes a row (orient="index") and ot_0mm, ot_1mm, ot_2mm become columns.
- `pd.merge(df, ot_df, on="guide_id", how="left")`: Left-joins the off-target counts onto your full 46-guide table (df). Guides with zero distal off-target hits weren't in offtargets, so they temporarily get NaN values after the left join.
- `.fillna(0).astype(int)`: Replaces those NaNs with 0 and converts the columns from floats (0.0) to clean integers (0).
- `.sort_values(by=[...])`: Sorts hierarchically—first fewest 0mm hits, then fewest 1mm hits, then fewest 2mm hits, and finally breaks ties by closest distance to the +50 bp TSS sweet spot.

df_ranked.to_csv(csv_out, index=False)

print(f"\nDone! Ranked CRISPRi sgRNAs saved to {csv_out}")
cols_to_show = [
    "guide_id", "strand", "pam_tss_offset", "gc_percent",
    "ot_0mm", "ot_1mm", "ot_2mm",
]
print(df_ranked[cols_to_show].head(10))

