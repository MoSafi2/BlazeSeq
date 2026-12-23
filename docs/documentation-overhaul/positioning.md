# BlazeSeq product positioning

## What similar projects promise

| Project | How it introduces itself | What this tells us |
| --- | --- | --- |
| [HTSlib](https://www.htslib.org/) and [noodles](https://github.com/zaeleus/noodles) | HTSlib identifies the data, I/O task and language. Noodles adds format coverage and specification compliance. | Lead with bioinformatics I/O for Mojo. A format list can establish scope later. |
| [Biopython SeqIO](https://biopython.org/wiki/SeqIO) | A uniform interface returns a common sequence object across formats. | Define what unified means here. BlazeSeq shares reader operations while retaining format-specific types. |
| [seq_io](https://docs.rs/seq_io/latest/seq_io/) | Fast FASTA and FASTQ parsing. Its [FASTQ reader](https://docs.rs/seq_io/latest/seq_io/fastq/struct.Reader.html) provides borrowed records, owned records and reusable record sets. | This is the closest comparison for ownership. Explain why a developer would choose each representation. |
| [BioNumPy](https://github.com/bionumpy/bionumpy) and [Oxbow](https://oxbow.readthedocs.io/en/latest/) | BioNumPy makes biological data usable with array operations. Oxbow prepares genomic data for analytics. | Describe what the next computation needs. A batch layout matters because a program can work on a whole column. |
| [NVBIO](https://developer.nvidia.com/nvbio) | A C++ framework for computational genomics. Its [sequence I/O](https://nvlabs.github.io/nvbio/group___sequence_i_o.html) connects read streams to host and device containers. | GPU batches have precedent. Specify what BlazeSeq takes care of before a Mojo kernel runs. |

This comparison covers public positioning and documented capabilities. It establishes neither exclusivity nor relative throughput.

## Product position

BlazeSeq is a unified, high-performance bioinformatics I/O layer for Mojo. The shared reader API is the central promise. FASTQ demonstrates its full range, including GPU support.

For developers building bioinformatics tools in Mojo, the key decision is how much data the next computation needs and how long it needs to keep it. A scan can inspect a temporary view. A program that retains selected records needs independent storage. A GPU kernel that consumes quality scores needs a batch of scores and read boundaries. The reader can supply each representation, saving the application from assembling it field by field.

**Working message**

**BlazeSeq is a unified, high-performance bioinformatics I/O layer for Mojo.**

Read sequence and annotation files through a common API. Borrow a view to inspect a record or keep an owned record for later. For FASTQ, the same reader can also return columnar batches or transfer selected fields to the GPU. Write records to plain or gzip-compressed files.

## Evidence and limits

- FASTQ, FASTA, FAI, BED, GFF3 and GTF readers share `next_view()`, `next_record()` and `read_into(record)`. The view borrows reader storage. An owned record survives the next read. Caller-provided records support storage reuse.
- The [FASTQ reader](../../blazeseq/fastq/reader.mojo) also returns [owned batches](../../blazeseq/fastq/record_batch.mojo) with separate identifier, sequence and quality buffers.
- [Device batches](../../blazeseq/fastq/device_reader.mojo) stage FASTQ on the host and transfer a supported field selection to the GPU. For example, a quality-only batch includes scores and read boundaries. The application supplies the kernel. Avoid claims of GPU parsing, arbitrary projections or universal batch support.
- The [output API](../../blazeseq/io/output.mojo) supports plain and gzip output. Describe it separately from GPU input capabilities.
