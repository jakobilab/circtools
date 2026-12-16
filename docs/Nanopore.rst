Nanopore module [New in 2.0]
********************************************************

The ``circtools nanopore`` module is designed to process Oxford Nanopore long-read sequencing datasets to detect and characterize full-length circular RNAs (circRNAs) and resolve their internal exon-intron structures. By handling rolling-circle amplification (RCA) concatemers (>5 kb) that span circular transcripts multiple times, the module identifies repeated back-splice junctions (BSJs) within a single read as direct physical evidence of circularity, distinguishing authentic circRNAs from linear artifacts or random ligation events.

While originally built upon the workflow developed for the circNick-LRS and circPanel-LRS protocols described in `Rahimi et al. (2021) <https://doi.org/10.1038/s41467-021-24975-z>`_ (`GitHub repository <https://github.com/omiics-dk/long_read_circRNA>`_), ``circtools nanopore`` performs reliably across diverse Nanopore circRNA library preparation and enrichment strategies (including CIRI-long protocols). The original codebase has been thoroughly modernized in Python 3 to replace legacy Perl scripts, reduce maintenance overhead, and introduce multi-threaded parallelization across core workflow steps—achieving a 3- to 4-fold runtime speedup over the original implementation.

In addition, ``circtools nanopore`` features an automated reference data retrieval and post-processing system backed by public repositories (UCSC Genome Browser and ENSEMBL), eliminating reliance on short-lived private drive links. Out of the box, the module supports human (``hg38``, ``hg19``), mouse (``mm10``, ``mm9``), pig (``susScr11``), rat (``rn6``, ``rn7``), and dog (``canFam6``), and can be easily extended to any additional species available in ENSEMBL and the UCSC Genome Browser via YAML configuration files.


Required tools and packages
--------------------------------
``nanopore`` depends on several external tools:

- `NanoFilt <https://github.com/wdecoster/nanofilt/releases>`_: Quality filtering of Nanopore data
- `bedtools <https://github.com/arq5x/bedtools2/releases>`_: Genome arithmetics
- `pblat <https://github.com/icebert/pblat/releases>`_: Alignment of Nanopore reads
- `samtools <https://github.com/samtools/samtools/releases>`_: Alignment manipulation

.. note::

    Using the official multi-architecture Docker image (supporting both ``amd64`` Linux and ``arm64`` Apple Silicon) provides all required external binaries as well as Python and R dependencies out of the box, with version-to-version reproducibility verified via continuous integration across Linux and macOS.


General usage
--------------

A call to ``circtools nanopore --help`` shows all available command line flags:

.. code-block:: bash

    usage: circtools.py [-h] (-r | -c | -d) [-s SAMPLE] [-R REFERENCE_PATH] [-O OUTPUT_PATH] [-C {hg19,hg38,mm9,mm10,susScr11,rn6,rn7,canFam6}] [-t THREADS] [-D] [-k]

    circular RNA detection in Oxford Nanopore data

    options:
      -h, --help            show this help message and exit
      -r, --run             Run the analysis
      -c, --check           Check the installation for required software.
      -d, --download        Download third-party data, such as genomes required for the analysis.

    Options:
      -s SAMPLE, --sample SAMPLE
                            Provide a sample input .fq.gz file that should be processed.
      -R REFERENCE_PATH, --reference-path REFERENCE_PATH
                            Provide a path for where the reference data is located. Default is './data'.
      -O OUTPUT_PATH, --output OUTPUT_PATH
                            Provide a path for where the output data is stored.
      -C {hg19,hg38,mm9,mm10,susScr11,rn6,rn7,canFam6}, --config {hg19,hg38,mm9,mm10,susScr11,rn6,rn7,canFam6}
                            Required. Select which genome build the sample is from, and specify which genome reference files should be used.
      -t THREADS, --threads THREADS
                            Number of threads for parallel steps. Default: 4.
      -D, --dry-run         Perform all of the input checks without starting the detection scripts.
      -k, --keep-temp       Keep all of the temporary files.


Setup: Check if external software is available
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

To verify that all external software dependencies are installed and accessible on your ``$PATH``, run:

.. code-block:: bash

    circtools nanopore -c

This produces the following output when all dependencies are found:

.. code-block:: bash

    Checking for bedtools
    Checking for NanoFilt
    Checking for pblat
    Checking for samtools

    All of the expected software requirements are present!

If a required binary is missing (for example, ``pblat``), an error message is reported:

.. code-block:: bash

    Checking for bedtools
    Checking for NanoFilt
    Checking for pblat
            Unable to find pblat!
    Checking for samtools

    ERROR: Some of the required software is missing!


Step 1: Download required data
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: bash

    circtools nanopore -d -R reference/ -C hg38

This command downloads and post-processes all required reference files for the human genome build ``hg38`` into ``reference/hg38/`` (creating directories automatically if they do not exist). Download URLs link directly to public databases such as the `UCSC Genome Browser <https://genome.ucsc.edu/>`_ and ENSEMBL, and are defined in YAML files stored in the `GitHub repository <https://github.com/jakobilab/circtools/tree/master/circtools/nanopore/config>`_.

Pull requests adding YAML configurations for additional species and genome builds are welcome!

The download progress and automatic post-processing steps are displayed in the terminal:

.. code-block:: bash

    Storing reference data in reference/
    Downloading genome.fa.gz: 100%|█████████████████████████████████████████████| 984M/984M [01:00<00:00, 16.3MB/s]
    Unpacking.
    Done.
    Downloading genome.chrom.sizes: 100%|██████████████████████████████████████| 11.7k/11.7k [00:00<00:00, 602kB/s]
    Downloading refFlat.csv.gz: 3.92MB [00:01, 3.22MB/s]
    Creating refFlat-based exon files
    Downloading gencode.csv.gz: 100%|█████████████████████████████████████████| 59.0M/59.0M [00:34<00:00, 1.70MB/s]
    Unpacking.
    Done.
    Creating GENCODE-based exon files
    Start parsing GTF file
    Downloading gencode_intron.bed.gz: 8.74MB [00:03, 2.51MB/s]
    Unpacking.
    Done.
    Downloading est.bed.gz: 444MB [03:20, 2.22MB/s]
    Unpacking.
    Done.

For ``hg38``, the resulting ``reference/hg38/`` directory occupies approximately 8 GB of disk space and contains:

.. code-block:: bash

    est.bed
    gencode.csv
    gencode.csv.exon.bed
    gencode.csv.exon.merge.bed
    gencode_intron.bed
    genome.chrom.sizes
    genome.fa
    refFlat.csv.gz
    refFlat.csv.merged.bed
    refFlat.csv.sort.bed
    refFlat.csv.unique.bed

The standardized file names are identical across all genome builds, separated by their genome-specific subdirectory.


Step 2: Run the nanopore pipeline
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

To run the main detection workflow, specify the reference directory (``-R reference/``), genome build (``-C hg38``), output directory (``-O results/``), and input gzipped FASTQ file (``-s human_nanopore.fastq.gz``). An example dataset consisting of `100k human brain Nanopore reads is available for download <https://github.com/jakobilab/circtools/raw/refs/heads/master/tests/data/human_nanopore.fastq.gz>`_ (full benchmark datasets are also publicly available under SRA accession ``SRR13225505`` for ``hg38`` and GSA accession ``CRR19420`` for ``mm10``). Supplying ``--threads`` enables parallel execution across multiple CPU cores:

.. code-block:: bash

    circtools.py nanopore -r -s human_nanopore.fastq.gz -R reference/ -C hg38 -O results/ --threads 16


Output files
------------

All output files are prefixed with the input sample name (the FASTQ filename minus its extension) and written to the directory specified by ``-O``:

.. code-block:: bash

    ls -la results/

    human_nanopore.circ_circRNA_exon_usage_length_of_exons.txt
    human_nanopore.circRNA_candidates.annotated.txt
    human_nanopore.novel.cryptic.spliced.exons.txt
    human_nanopore.novel.exons.2reads.filter.bed
    human_nanopore.novel.exons.2reads.phases.tab
    human_nanopore.Potential_multi-round_circRNA.fa
    human_nanopore.scan.circRNA.psl.split.merge.flank2.allExons.10reads.bed
    human_nanopore.scan.circRNA.psl.split.merge.flank2.allExons.20reads.bed
    human_nanopore.scan.circRNA.psl.split.merge.flank2.allExons.2reads.bed
    human_nanopore.scan.circRNA.psl.split.merge.flank2.allExons.3reads.bed
    human_nanopore.scan.circRNA.psl.split.merge.flank2.allExons.50reads.bed
    human_nanopore.scan.circRNA.psl.split.merge.flank2.allExons.5reads.bed
    human_nanopore.scan.circRNA.psl.split.merge.flank2.allExons.bed
    human_nanopore.scan.circRNA.psl.split.merge.flank2.allExons.notGencode.bed
    human_nanopore.scan.Potential_multi-round_circRNA.psl.annot.bed
    human_nanopore.scan.Potential_multi-round_circRNA.psl.annot.count.txt

Primary circRNA candidate table
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``<sample>.circRNA_candidates.annotated.txt``: The primary summary table of detected full-length circRNAs, annotated against GENCODE, RefFlat, EST, and intronic reference tracks. Each row represents a unique circRNA locus and contains 19 tab-separated columns:

.. code-block:: bash

     1  internal_circRNA_name
     2  chr
     3  start
     4  end
     5  description
     6  BSJ_reads
     7  strand
     8  gene
     9  reserved
    10  reserved
    11  reserved
    12  mean_read_coverage
    13  mean_gene_coverage
    14  mean_exon_coverage
    15  mean_EST_coverage
    16  mean_intron_coverage
    17  min_exon_adjust
    18  max_exon_adjust
    19  mean_exon_adjust

Multi-round concatemer evidence
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``<sample>.Potential_multi-round_circRNA.fa``: FASTA file containing candidate rolling-circle concatemer reads that traverse the full circRNA sequence multiple times (averaging ~2.0–2.1 rounds per read across benchmark datasets), providing physical validation of circularity.
- ``<sample>.scan.Potential_multi-round_circRNA.psl.annot.bed``: Genomic BED coordinates and annotations of aligned multi-round concatemer segments.
- ``<sample>.scan.Potential_multi-round_circRNA.psl.annot.count.txt``: Per-circRNA counts of supporting multi-round reads.

Internal exon-intron structure and novel splicing
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``<sample>.circ_circRNA_exon_usage_length_of_exons.txt``: Summary of internal exon composition and exon lengths resolved across full-length circular isoforms.
- ``<sample>.novel.cryptic.spliced.exons.txt``: Catalog of unannotated (cryptic) spliced exons identified within circular transcripts.
- ``<sample>.novel.exons.2reads.filter.bed`` & ``<sample>.novel.exons.2reads.phases.tab``: Filtered BED coordinates (supported by at least 2 reads) and splice-phase information for novel internal exons.

Filtered BED tracks and downstream integration
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``<sample>.scan.circRNA.psl.split.merge.flank2.allExons.bed``: Complete BED track of all detected full-length circRNA exon structures.
- ``<sample>.scan.circRNA.psl.split.merge.flank2.allExons.{2,3,5,10,20,50}reads.bed``: Stringency-filtered BED tracks stratified by minimum BSJ read support (2, 3, 5, 10, 20, or 50 reads) for direct visualization in genome browsers (e.g., IGV or UCSC Genome Browser).
- ``<sample>.scan.circRNA.psl.split.merge.flank2.allExons.notGencode.bed``: Subset of detected circRNA structures containing exonic regions not present in standard GENCODE annotations.

.. tip::

    The output BED files generated by ``circtools nanopore`` can be passed directly into downstream ``circtools 2.0`` modules—including ``circtools padlock`` (to design 10x Xenium spatial transcriptomics padlock probes targeting detected BSJs) and ``circtools conservation`` (to evaluate cross-species sequence conservation across human, mouse, rat, pig, and dog).


Benchmark performance
---------------------

In published benchmarks (`Kulkarni et al., BMC Bioinformatics 2026 <https://doi.org/10.1186/s12859-026-06517-w>`_), ``circtools nanopore`` was evaluated against `CIRI-long <https://doi.org/10.1038/s41587-021-00842-6>`_ across independent mouse and human Nanopore datasets generated with distinct library preparation protocols:

- **Higher sensitivity and F1-score**: On mouse data (``CRR19420``, ``mm10``, 1.35M reads), ``circtools nanopore`` identified 8,128 unique circRNAs (vs. 1,993 for CIRI-long), achieving an F1-score of **0.868** (recall 0.95, precision 0.80) compared to **0.076** for CIRI-long. On human brain data (``SRR13225505``, ``hg38``, 4.27M reads), it recovered 16,836 unique circRNAs (vs. 224 for CIRI-long), achieving an F1-score of **0.749** (recall 0.69, precision 0.82) compared to **0.428** for CIRI-long.
- **High splice-site and database validation**: Across benchmark datasets, 93%–98% of circRNAs detected by ``circtools nanopore`` exhibited canonical ``AGGT`` back-splice motifs (vs. 76% for CIRI-long), with 77%–80% of exclusive calls independently confirmed in `circAtlas 3.0 <https://doi.org/10.1093/nar/gkad770>`_.
- **Parallelized runtime efficiency**: Python 3 refactoring and multi-threaded execution reduced runtimes by 3- to 4-fold compared to the original implementation (completing in 25 minutes on ``CRR19420`` and 77 minutes on ``SRR13225505`` using 100 CPU threads).