# NGS Quality Assessment

## 1. What is this project?
Next-generation sequencing (NGS) machines produce millions of short DNA "reads".
Some reads have errors or unwanted material. This project checks several samples,
compares them and reports which ones need attention before further analysis.

**The example data is SIMULATED.** It has 6 samples of 20,000 reads (100 bp each),
with problems added on purpose. It is not from a real experiment.

## 2. How it works
    FASTQ files  ->  FastQC  ->  analyze_qc.py  ->  tables, charts, report
    (raw reads)      (checks each sample)  (compares samples)

A **FASTQ file** stores each read with a quality score for every base.
**FastQC** is a standard tool that summarizes one FASTQ file.

## 3. Words you will see
| Term | Meaning |
|---|---|
| Phred score (Q) | Confidence in a base. Q20 = 1 error in 100, Q30 = 1 in 1,000. |
| 3' end | The end of a read. Quality often drops here. |
| Adapter | Lab-added DNA used for sequencing. It should be trimmed off if it appears in reads. |
| Duplication | The same sequence appearing many times. |
| GC content | Percentage of bases that are G or C. Each organism has a typical value. |
| Trimming | Cutting away poor-quality or adapter sequence. |

## 4. What is checked
"Review" cut-offs are choices made for this project, not universal rules.

| Metric | Review if | Possible cause | What to do |
|---|---|---|---|
| Lowest median Q | below 25 | Signal weakening during the run | Quality-trim |
| Max adapter % | above 5 | DNA fragments shorter than the read | Trim adapters |
| Duplication % | above 30 | Too much PCR or little starting DNA (can be normal in RNA-seq) | Check library preparation |
| GC % | more than 4 points from the batch median | Possible contamination | Screen with Kraken2 or FastQ Screen |

The report also shows read count, mean Q and the share of reads with mean Q of 30 or more.

## 5. Example results
| Sample | What was simulated | Result |
|---|---|---|
| S1_good, S2_good | No problem | No issue flagged |
| S3_low3prime | Quality falls toward the 3' end | Quality flagged |
| S4_adapter | Adapter in some reads | Adapter flagged |
| S5_duplicated | Many repeated reads | Duplication flagged |
| S6_contaminated | DNA with a different GC content mixed in | GC flagged |

## 6. What is in the folder
| Item | Purpose |
|---|---|
| scripts/simulate_reads.py | Creates the example reads |
| scripts/analyze_qc.py | Compares samples, draws charts, writes the report |
| data/ | FASTQ files (created by the first script; not included in the zip) |
| results/qc_report.html | Final report; open in a web browser |
| results/sample_metrics.csv | Numbers for each sample |
| results/fastqc_flags.csv | FastQC pass / warn / fail for each check |
| results/*.png | Charts |
| results/fastqc/ | Original FastQC reports |

## 7. Reading the charts
- **quality.png**: higher is better; a falling line means worse bases at that position.
- **adapter.png**: a rising line means adapter is present.
- **gc.png**: an extra peak or shoulder can suggest contamination.
- **comparison.png**: bars compare the samples side by side.
- **status.png**: green = pass, yellow = warn, red = fail.

## 8. How to run it
You need FastQC, Python 3.9 or newer, pandas and matplotlib.
Run these in a terminal (Linux, macOS or WSL), from the project folder.

Install the Python libraries:

    pip install pandas matplotlib

Run the example:

    python scripts/simulate_reads.py
    mkdir -p results/fastqc
    fastqc -o results/fastqc data/*.fastq.gz
    python scripts/analyze_qc.py results/fastqc -o results --note "SIMULATED example data"

Use your own data:

    mkdir -p my_fastqc my_results
    fastqc -o my_fastqc /path/to/*.fastq.gz
    python scripts/analyze_qc.py my_fastqc -o my_results

For paired-end data, the R1 and R2 files appear as separate samples.

## 9. Limitations
- Passing these checks does not guarantee good downstream results.
- Mapping rate and genome coverage are not measured.
- A GC difference does not prove contamination.
- Trimming is recommended but not performed. After trimming, run FastQC again.
