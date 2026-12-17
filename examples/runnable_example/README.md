# PG-DIA runnable example

This directory supplies the data used by the repository's `test` profile. It is
a small, single-sample example for checking pipeline setup and execution. All
RNA-seq, variant, reference, and DIA-MS content is simulated and must not be
used to evaluate identification sensitivity, quantitative accuracy, or
biological performance.

## What the example exercises

The test run reads a coordinate-sorted RNA-seq BAM, performs the RNA variant
calling and filtering steps, assembles transcripts, builds variant and isoform
protein entries, combines them with the reference proteins, searches the
simulated DIA data with DIA-NN, and post-processes the DIA-NN report.

To keep the example small, variant annotation is not recomputed because a VEP
cache is much larger than the test data. The bundled VEP-style annotated VCF is
therefore used by the protein-database branch. Variant calling and filtering
still run and can be inspected in the Nextflow work directory.

The example includes two unannotated splice junctions in `SIM_TX001`. The
simulated reads skip bases 637–819 or 694–819 of `chrSim` (1-based, inclusive).
Both splice paths preserve the reading frame. The test profile requests
complete ORFs and skips start-site model training on this two-transcript set.
The simulated DIA data include a peptide spanning each splice junction and
one carrying the M1I substitution. These sequences are absent from the
reference FASTA and enter the search database through the RNA-seq workflow.

## Included inputs

| File                                               | Purpose                                                                   |
| -------------------------------------------------- | ------------------------------------------------------------------------- |
| `samplesheet.csv`                                  | One-row PG-DIA input sheet linking the RNA-seq and DIA-MS files           |
| `data/simulated_rna_isoforms.bam` and `.bai`       | Default alignment with reference and splice-junction reads               |
| `data/simulated_rna.bam` and `.bai`                | Original reference-only control with no novel isoforms                   |
| `data/simulated_genome.fasta`, `.fai`, and `.dict` | Small reference genome and indexes                                        |
| `data/simulated_annotation.gtf`                    | Matching gene and transcript annotation                                   |
| `data/simulated_vep_annotated.vcf`                 | One pre-annotated missense variant for database construction              |
| `data/simulated_dia.mzML`                          | Indexed mzML with 281 MS1 and 1,405 MS2 scans in five DIA windows        |
| `data/simulated_dia_ground_truth.tsv`              | 294 simulated precursors with peptide class, protein ID, m/z and apex time |
| `data/simulated_proteins.fasta`                    | Ten synthetic reference proteins, including the SIM_TX001 variant template |

## Step 1: install the runtime

The example requires:

- Nextflow 24.10.5 or later
- Java 17 or later
- Docker, with permission to run containers
- a Docker image built from [DIA-NN 2.0.2 for Linux](https://github.com/vdemichev/DiaNN/releases/download/2.0/DIA-NN-2.0.2-Academia-Linux.zip) ([build instructions](../../README.md#build-the-dia-nn-docker-image-locally))

Check the first three requirements:

```bash
nextflow -version
java -version
docker version
```

## Step 2: configure DIA-NN

The default profile expects a local Docker image named `127.0.0.1/diann-2.0.2:latest` and the
executable `/diann-2.0.2/diann-linux` inside that image. Nextflow also needs
`ps` from `procps`. Check both before running the example.

```bash
docker run --rm --pull=never 127.0.0.1/diann-2.0.2:latest \
  sh -ec 'ps -p $$ >/dev/null && test -x /diann-2.0.2/diann-linux'
```

The check exits silently on success. If `ps` is missing,
[rebuild the image](../../README.md#build-the-dia-nn-docker-image-locally).

If the image tag or executable differs, set both values before running:

```bash
export PGDIA_DIANN_IMAGE="your-local-diann-image:tag"
export PGDIA_DIANN_TAG="your-local-diann-image:tag"
export PGDIA_DIANN_BIN="/path/inside/container/diann-linux"
```

For an image tar file, set `PGDIA_DIANN_IMAGE` to the tar path and
`PGDIA_DIANN_TAG` to the image tag that should be assigned after loading it.
These variables affect only the test profile and avoid editing workflow files
for machine-specific paths.

## Step 3: inspect and validate the configuration

Run all commands from the repository root. The first command resolves the test
profile without launching tasks. The second validates the sample sheet and
constructs the execution graph without running the full workflow.

```bash
nextflow config -profile test,docker
nextflow run main.nf \
  -profile test,docker \
  --outdir results/test \
  -preview
```

## Step 4: run the example

The complete run can take several minutes and downloads workflow containers if
they are not already cached.

```bash
set -o pipefail
mkdir -p results/test/pipeline_info
nextflow run main.nf \
  -profile test,docker \
  --outdir results/test \
  -with-report results/test/pipeline_info/execution_report.html \
  -with-trace results/test/pipeline_info/execution_trace.txt \
  -with-timeline results/test/pipeline_info/execution_timeline.html \
  2>&1 | tee results/test/pipeline_info/nextflow.log
```

The profile uses Docker, limits each task to four CPUs, 15 GB memory, and one
hour, and assigns two threads to DIA-NN. To resume after an interrupted run,
append `-resume` before the log redirection. Monitor progress in the terminal or
inspect `results/test/pipeline_info/nextflow.log` and the trace file.

## Step 5: check the outputs

The key expected paths are listed in
[`expected_outputs/README.md`](expected_outputs/README.md). A successful run
should include the per-sample combined protein database and DIA-NN report under
`results/test`.

Look for these sequences in the `Stripped.Sequence` column of the two matrices.
The [ground truth](data/simulated_dia_ground_truth.tsv) lists the signals inserted
into the mzML. DIA-NN determines which identifications pass the search filters.

| Peptide class | Sequence | Charge | Apex (min) | Matrix |
|---|---|---|---|---|
| Reference | `LGEYGFQNALIVR` | 2+ | 11.25 | `SIM_DIA_ref_matrix.tsv` |
| Variant (M1I) | `IVLGHENR` | 2+, 3+ | 4.50 | `SIM_DIA_novel_matrix.tsv` |
| Isoform (skips 694–819) | `LGEYEIYNSNNQK` | 2+, 3+ | 8.25 | `SIM_DIA_novel_matrix.tsv` |
| Isoform (skips 637–819) | `FQGQVLDSLQIYNSNNQK` | 3+ | 12.75 | `SIM_DIA_novel_matrix.tsv` |

## Regenerate the fixtures

Regeneration is optional because all inputs are included. Python uses only its
standard library; `samtools` is additionally required for BAM and reference
indexes.

```bash
python3 examples/runnable_example/generate_simulated_dia.py
python3 examples/runnable_example/generate_workflow_inputs.py
xmllint --noout examples/runnable_example/data/simulated_dia.mzML
samtools quickcheck examples/runnable_example/data/simulated_rna_isoforms.bam
```

The generators are deterministic and reproduce the committed fixtures.
