scRecounter
===========

# This code folked from https://github.com/ArcInstitute/scRecounter

A Nextflow pipeline to re-process single-cell RNA-seq data from the Sequence Read Archive (SRA) with integrated process tracking and error handling.

# Workflow

* **User provides:**
  * A table of samples & associated accessions (CSV format)
  * Associated files required:
    * A table of barcodes to use for cell barcode and UMI identification (`data/barcodes.csv`)
    * A table of STAR index directories to use for mapping (`data/star_indices.csv`)
    * A .env.local file including DB information

* **Pipeline:**
  * Initialize process tracking for experiment monitoring in SQL
  * Load accessions from provided table
  * Run `sra-stat` to check file sizes and filter out files exceeding the maximum size limit
  * For each accession:
    * Use `fastq-dump` to download a subset of reads as fastq files from the SRA
    * Determine the "best" STAR parameters by mapping the reads using various parameter combinations
      * Parameters: version of cell barcodes, cell barcode length, UMI length, strand, STAR reference index
      * The STAR parameters are selected based on the fraction of valid barcodes
    * Download all reads: `prefetch` the run once, then `fasterq-dump`; if that does not yield valid paired reads, `fastq-dump` on the same prefetched run (no spot cap; see `bin/fq-dump.py`)
    * Map the reads with STARsolo using the "best" STAR parameters
  * Track individual accession results and completion status in SQL

# Manuscript
## Original paper
**scBaseCamp: An AI agent-curated, uniformly processed, and continually expanding single cell data repository**.
Nicholas D Youngblut, Christopher Carpenter, Jaanak Prashar, Chiara Ricci-Tam, Rajesh Ilango, Noam Teyssier,
Silvana Konermann, Patrick Hsu, Alexander Dobin, David P Burke, Hani Goodarzi, Yusuf H Roohani.
bioRxiv 2025.02.27.640494; doi: [https://doi.org/10.1101/2025.02.27.640494](https://doi.org/10.1101/2025.02.27.640494)

# Installation

## Conda install

The pipeline creates its conda environments with `conda` (`conda.useMamba = false` in `-profile conda`).

## Nextflow install

It is easiest to install Nextflow using `mamba` (or `conda`).

```bash
mamba create -n nextflow_env -c bioconda nextflow=25.04.6 -c psql
mamba activate nextflow_env
```

All other dependencies will be installed by Nextflow.


## Pipeline install

### Clone the repo

```bash
git clone https://github.com/bioinfo-tsukuba/scRecounter \
  && cd scRecounter
```

### Pipeline conda environments (if running locally)

The pipeline uses conda environments to manage dependencies (`envs/download.yml`, `envs/star.yml`, `envs/tracker.yml`).
Nextflow creates them on the first run in `/home/<user>/nextflow/conda-cache/scRecounter`.

**Note:** it can take a while to create the environments.

# Usage

## Configuration Parameters

Key parameters in `nextflow.config`:
- `max_accessions`: Maximum accessions per sample for STAR parameter testing (default: 1) 
- `max_spots`: Maximum reads for STAR parameter assessment (default: 1,000,000)
- `max_sra_size`: Maximum SRA file size in GB to process (default: 300GB)
- `min_read_len`: Minimum read length threshold (default: 26bp)
- `publish_mode`: `publishDir` mode (default: `copy`; `-profile lustre` sets `link`)

## Input Files

### Accessions table (Required)

CSV file listing samples and their associated SRA experiment accessions, given with `--accessions`
(the pipeline stops if it is missing).

Example format:

| sample      | accession   | organism |
|-------------|-------------|----------|
| SRX22716300 | SRR27024456 | human    |
| SRX25994842 | SRR30571763 | mouse    |

or 

| sample | accession | download_url | organism |
|-------------|-------------|----------|----------|
| SRX12280794 | SRR15992285 | https://ddbj.nig.ac.jp/public/ddbj_database/dra/sralite/ByExp/litesra/SRX/SRX122/SRX12280794/SRR15992285/SRR15992285.sra | human
| SRX12101437 | SRR15808974 | https://ddbj.nig.ac.jp/public/ddbj_database/dra/sralite/ByExp/litesra/SRX/SRX121/SRX12101437/SRR15808974/SRR15808974.sra | human
| SRX12101437 | SRR15808975 | https://ddbj.nig.ac.jp/public/ddbj_database/dra/sralite/ByExp/litesra/SRX/SRX121/SRX12101437/SRR15808975/SRR15808975.sra | human

If you provide download_url, scRecounter tries to download from the url.

### Barcode table (Required)

CSV file (`data/barcodes.csv`) listing cell barcode files for different 10x chemistry versions.

Example format:

| name             | cell_barcode_length | umi_length | file_path                                                                |
|------------------|---------------------|------------|--------------------------------------------------------------------------|
| 737K-arc-v1      | 16                  | 12         | /path/to/barcodes/737K-arc-v1.txt      |
| 737K-august-2016 | 16                  | 12         | /path/to/barcodes/737K-august-2016.txt |
| 3M-february-2018 | 16                  | 10         | /path/to/barcodes/3M-february-2018.txt |

### STAR index table (Required)

CSV file (`data/star_indices.csv`) listing pre-built STAR genome indices.

Example format:

| Organism | Star Index Path                                                                   |
|----------|-----------------------------------------------------------------------------------|
| human    | /path/to/genomes/Index        |
| mouse    | /path/to/genomes/Index  |

You need to prepare index files using STAR. 
We downloaded the genome annotations from gencode.

Prepare STAR index
```bash
STAR --runMode genomeGenerate \
    --runThreadN 20 \
    --genomeDir "Index/" \
    --genomeFastaFiles "path/to/genome.fa" \
    --genomeSAindexNbases 14 \
    --genomeChrBinNbits 18 \
    --genomeSAsparseD 3 \
    --limitGenomeGenerateRAM 17179869184 \
    --sjdbGTFfile "path/to/gtf" \
    --sjdbOverhang 100
```

## Process Tracking

scRecounter includes PostgreSQL-based process tracking for monitoring pipeline execution status. This feature tracks experiment progress and error states in a local database.

### Process Tracking Setup (Required)

1. **Prepare PostgreSQL:**
```bash
docker pull postgres:16
docker compose up -d
```

2. **Create database and user:**
```bash
# Add account
psql "host=localhost user=admin dbname=appdb password=PLEASE_SET_ADMIN_PASSWARD" -c "CREATE USER YOURACCOUNT WITH PASSWORD 'YOURPASSWORD';"
# Add table
psql "host=localhost user=admin dbname=appdb password=PLEASE_SET_ADMIN_PASSWARD" -c "CREATE TABLE IF NOT EXISTS public.experiment_process (id text primary key, experiment_id text, srx_accession text, organism text, analysis_date date, process_type text, status integer, start_datetime timestamp, finish_datetime timestamp, path text, process_id text, accessions_file text);"
# Add permission
psql "host=localhost user=admin dbname=appdb password=PLEASE_SET_ADMIN_PASSWARD" -c "GRANT SELECT, INSERT, UPDATE, DELETE ON public.experiment_process TO YOURACCOUNT;"
```

3. **Configure environment:**
The `.env.local` file contains database connection settings:
```
LOCAL_DB_HOST=localhost
LOCAL_DB_NAME=appdb
LOCAL_DB_USER=USER_NAME
LOCAL_DB_PASSWORD=PASSWORD
LOCAL_DB_PORT=PORT_ID
```

Process tracking is always on: `main.nf` runs `PROCESS_TRACKER_START` / `PROCESS_TRACKER_FINISH` for every accession.
For details (status values, duplicate check, resume), see [PROCESS_TRACKER_INTEGRATION.md](./PROCESS_TRACKER_INTEGRATION.md).

## Running the Pipeline

### Basic Usage

The command used for the Cell-IO mapping on HOKUSAI (one run per unit of accessions):

```bash
nextflow -log OUTPUTDIR.log run main.nf \
  -work-dir      WORKDIR \
  -c             config/resources.config \
  -profile       conda,trace,report,vm_resilient,lustre \
  --barcodes     data/my_barcodes.csv \
  --star_indices data/my_star_indices.csv \
  --accessions   ACCESSIONS.csv \
  --output_dir   OUTPUTDIR
```

- `config/resources.config` sets the local executor limits (cpus / memory of the machine).
- `-profile vm_resilient` retries the per-accession processes twice and then skips only the failed task.
- Add `-resume <session id>` to continue an interrupted run from the Nextflow cache.

Profiles kept in `config/profiles.config`: `conda`, `trace`, `report`, `vm_resilient`, `lustre`.

### Running on a Lustre filesystem (e.g. HOKUSAI): publish via hardlink

On Lustre-backed storage, the final `publishDir` step fails with `ENODATA`:

```
Failed to publish file: .../resultsSolo.out/GeneFull/Summary.csv; to: .../STAR/.../Summary.csv [copy]
No data available
```

**Cause:** Java's `Files.copy` does not work on Lustre and returns `ENODATA`
("No data available"), which aborts the run at the publish step. The failure
occurs regardless of JDK version — JDK 21+ fails in the `copy_file_range()`
syscall (`LinuxNativeDispatcher.directCopy0`), and JDK 17 fails later in
`UnixCopyFile.copyFile` (extended-attribute copy). Switching the JDK alone is
therefore **not** sufficient.

**Fix — publish by hardlink instead of copy.** Add the `lustre` profile, which
sets `publish_mode = "link"`. Hardlinks (`link()`) copy neither data nor
attributes, so they avoid the failing syscalls entirely, and the results persist
after the work directory is cleaned:

```bash
nextflow run main.nf \
  -profile conda,trace,report,vm_resilient,lustre \
  ...
```

Equivalently, pass `--publish_mode link` directly.

**Requirement:** hardlinks only work within a single filesystem, so `-work-dir`
and `--output_dir` must be on the **same Lustre mount**. Verify with:

```bash
stat -f -c %i <work_dir> <output_dir>   # same value => same filesystem => link OK
```

If they are on different mounts, keep `publish_mode = "copy"` and instead place
the work directory and output directory on the same Lustre filesystem.

# Output Structure

Results are organized in the `output_dir` (default: `results/`):

```
results/
├── STAR/
│   └── [SAMPLE_ID]/
│       ├── Gene/
│       ├── GeneFull/
│       ├── GeneFull_Ex50pAS/
│       ├── GeneFull_ExonOverIntron/
│       ├── Velocyto/
│       └── [ACCESSION_ID]/
│           ├── merged_star_params.csv
│           └── selected_star_params.json
├── logs/
│   └── [SAMPLE_ID]/
│       └── [workflow_logs].log
├── nf-report/
└── nf-trace/
```
