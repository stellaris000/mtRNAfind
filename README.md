# mtRNAfind 0.311

mtRNAfind discovers mitochondrial RNA coordinate candidates from same-read 5′ and 3′ endpoints in long-read RNA-seq. It operates on an alignment-derived SSC file and does not use an annotation during candidate discovery.

The generated GTF is a coordinate-candidate display track, not a validated transcript annotation.

中文说明见 [README_zh.md](README_zh.md).

## System requirements and tested environment

Software version: mtRNAfind 0.311.

The software requires Python 3.10 or later and has been tested with Python 3.10–3.13 on GitHub-hosted Ubuntu runners.

The reference test environment was:

- Operating system: Ubuntu 24.04.5 LTS (x86_64)
- CPU: Intel Xeon 6975P-C (4 vCPUs)
- RAM: 15 GiB
- Python: 3.12.16
- NumPy: 2.2.6
- pandas: 2.3.3
- Matplotlib: 3.10.9
- pysam: 0.24.0
- Bash: 5.2.21

No GPU or other non-standard hardware is required for the supplied SSC demonstration.

## Installation

Clone the repository and install the Python dependencies:

```bash
git clone https://github.com/stellaris000/mtRNAfind.git
cd mtRNAfind
python3 -m pip install -r requirements.txt
```

### Installation time

Installing the Python dependencies in a fresh virtual environment without using the pip cache takes approximately 10 seconds in the reference test environment.

Installation time may vary with network speed, hardware and package availability.

## One-command example

The repository includes an MT-only SSC file derived from the publicly available SG-NEx A549 direct RNA sequencing sample.

Run the following command from the repository root:

```bash
bash examples/sgnex_a549/run_demo.sh
```

The script uses the recorded mtRNAfind 0.311 A549 parameters and creates `examples/sgnex_a549/output/`. It does not overwrite an existing output directory.

The output includes:

- A GTF file containing high-confidence coordinate candidates.
- Detailed candidate and clustering audit tables.
- Recorded run parameters.
- Copies of the input and analysis code.

The example input and citation requirements are documented in [DATA_PROVENANCE.md](examples/sgnex_a549/DATA_PROVENANCE.md).

In addition to the high-confidence GTF, `results/tables/annotation_free_supercluster_table.tsv` records all discovered coordinate candidates, including candidates that did not pass the display threshold. These records are retained for further user review.

### Demo runtime and expected results

The supplied A549 SSC demonstration contains 91,996 read-level endpoint observations and 34,616 distinct endpoint pairs.

The demonstration completes in approximately 1 second in the reference test environment and produces 14 coordinate candidates in the high-confidence GTF.

The reported runtime includes SSC processing, endpoint-pair aggregation, noise filtering, clustering, candidate selection and output generation. It excludes dependency installation and upstream BAM-to-SSC conversion.

Automated testing results are available through [GitHub Actions](https://github.com/stellaris000/mtRNAfind/actions/runs/49247527976).

## Run your own SSC input

Provide an SSC path, a new output directory and a sample name. All other parameters use mtRNAfind 0.311 defaults (`MT`, 16,569 bp and `full` mode).

```bash
python3 code/annotation_free_adaptive_depth.py \
  --ssc examples/sgnex_a549/SGNex_A549_directRNA_replicate6_run1.doradov300.sup.mt.sorted_flnc.ssc \
  --outdir results/a549_default \
  --sample-id SGNex_A549_directRNA_replicate6_run1
```

To override selected parameters, add them to the same command. For example:

```bash
python3 code/annotation_free_adaptive_depth.py \
  --ssc examples/sgnex_a549/SGNex_A549_directRNA_replicate6_run1.doradov300.sup.mt.sorted_flnc.ssc \
  --outdir results/a549_custom \
  --sample-id SGNex_A549_directRNA_replicate6_run1 \
  --run-mode data \
  --adaptive-depth-mode fixed \
  --density-min-raw-pair-support 25 \
  --display-min-cluster-support 1000 \
  --display-score-threshold 0.55
```

`--display-score-threshold` defaults to `0.40` and sets the minimum candidate display score. Raising it makes output more conservative and usually reduces the number of candidates; lowering it relaxes the filter and usually increases the number of candidates. The effective threshold also has a sample-relative lower bound.

To view all available parameters:

```bash
python3 code/annotation_free_adaptive_depth.py --help
```

## Optional: prepare an SSC from BAM

If you already have an SSC, skip this step.

`code/bam2ssc.py` is a separate upstream converter. It requires `pysam` in the same Python environment and `samtools` on `PATH`.

Use a coordinate-sorted, indexed BAM and a matching reference FASTA with a `.fai` index. The BAM contig name must match the FASTA sequence name.

See the official [pysam](https://pysam.readthedocs.io/en/latest/) and [samtools](https://www.htslib.org/doc/) documentation for installation and indexing.

From the repository root, replace the following paths with your own and choose a new output directory:

```bash
python3 code/bam2ssc.py \
  --reference /path/to/MT.fa \
  --bam /path/to/sample.mt.sorted.bam \
  --output results/ssc_sample \
  --threads 4
```

Run mtRNAfind using the generated SSC:

```bash
python3 code/annotation_free_adaptive_depth.py \
  --ssc results/ssc_sample/sample.mt.sorted_flnc.ssc \
  --outdir results/mtfind_sample \
  --sample-id sample
```

For each BAM, the converter writes:

- `*_flnc.ssc`: per-read endpoint records.
- `*_ssc.count`: summary counts.

By default, the converter excludes secondary and supplementary alignments. It overwrites same-named outputs in an existing directory, so use a fresh `--output` path.

mtRNAfind reads only `*_flnc.ssc`; it does not require the BAM, reference FASTA, indexes or count file. Samtools is not required when running mtRNAfind directly from an SSC file.

The mtRNAfind defaults `MT` and 16,569 bp are for human mitochondrial input. Set `--chrom` and `--sequence-length` appropriately for other references.

## Repository contents

- `code/annotation_free_adaptive_depth.py`: mtRNAfind discovery program.
- `code/bam2ssc.py`: optional BAM-to-SSC converter.
- `code/gtf_coordinate_benchmark.py`: optional post-run coordinate-comparison module.
- `examples/sgnex_a549/`: real-data SSC example, demonstration script and data provenance.
- `tests/test_seed_backfill.py`: regression tests for seed/backfill clustering.
- `requirements.txt`: Python dependencies.

## Quick check

To check the software version:

```bash
python3 code/annotation_free_adaptive_depth.py --version
```

To run the regression tests:

```bash
python3 -m unittest discover -s tests -v
```

## License

mtRNAfind is released under the MIT License. See [LICENSE](LICENSE) for details. The bundled example data are subject to their original source terms; see [DATA_PROVENANCE.md](examples/sgnex_a549/DATA_PROVENANCE.md).
