# BlazeSeq documentation content map

## Issues identified in the original draft

- The README, homepage, Try page and installation guide each introduce a first run. A visitor has to work out which instructions apply to a checkout and which apply to a new project.
- The homepage explains FASTQ syntax before the reader model. The general reading guide covers quality scores and pairs. A BED user has to separate shared behavior from FASTQ details.
- Failure handling is split between reading and ownership. Readers need to know when data is checked and whether their result is complete even if they keep no records.
- Performance currently features a plain TSV table. Visitors evaluating sequence or annotation I/O need measurements for the operation and format they use.

## Entry points

| Reader question | Primary home | Scope and next step |
| --- | --- | --- |
| I found the repository. Can I run it here? | README | State the purpose and show how to add the GitHub dependency with Pixi. Link to the quick start for setup and expected output, the format index for coverage and contributor instructions for development. |
| Would BlazeSeq fit my tool? | Landing page | Show the reader model in code. Below it, help visitors judge data ownership, format coverage and whether FASTQ batches or GPU transfers apply. Link to the overview, quick start and performance evidence. |
| How do I use the library? | Getting started | Introduce the shared API, show the Pixi GitHub dependency and verify a single FASTQ program. Explain storage and error handling through the example. |

## Landing page code panel

Label the panel FASTQ. Start on Views. Use the same input path and reader construction in each independent example. Keep the tabs in a fixed order and make selection keyboard accessible. Each excerpt should come from a tested program with a link to the complete source. Keep imports and setup available there.

| Tab | What the example demonstrates | Check against the quick-start sample |
| --- | --- | --- |
| Views | Inspect the identifier and length with `next_view()` before advancing. | Three identifiers with lengths of 25. |
| Records | Keep the first read from `next_record()` and use it after reading the second. | The retained identifier still belongs to the first read. |
| Batches | Use `next_batch(2)`, `len(batch)` and `batch.seq_len()` to report reads and bases per batch. | Two reads and 50 bases, then one read and 25 bases. |
| GPU | Use `device_batches[Seq[Encoding.raw]]` to supply sequences and end offsets to the GC kernel. Link to the end-to-end guide. | Per-read results match the CPU calculation. |

Keep the learning goal visible with one short caption per tab. Follow the panel with a linked table of supported biological formats, then **Main features** in three columns. Explain what carries across formats, how BlazeSeq improves CPU throughput and which FASTQ fields can be transferred to the GPU. Link to the shared model, performance guide and GPU workflow respectively. Avoid repeating the code.

## Handbook order

| Section | Pages and responsibilities |
| --- | --- |
| Getting started | Combine the overview and quick start on one page. Redirect Try and Install to the quick-start section. |
| Reading and writing | **Views and records** covers lifetimes, copies and storage reuse. **Validation and errors** covers checked reads, iterator termination, delayed validation and completeness. **Writing and compression** covers destinations, gzip, finalization and partial output. |
| File formats | A capability table links to short operational guides for FASTQ, FASTA, FAI, BED, GFF3 and GTF. List generic delimited text separately. |
| Task guides | Filter and compress reads, read paired files, process FASTQ batches, transfer FASTQ fields to the GPU, stream long FASTA sequences. Each guide starts from a concrete input and ends with a verifiable result. Link to the format page for constraints. |
| Performance | Organize by operation and format. Identify work performed, validation, input, compression, environment, units and reproducibility. Link to raw measurements. Document memory budgets and distinguish transfer cost from kernel execution. |
| API reference | Generate Mojo declarations from source. Document parameters, return values, lifetimes, errors and side effects at the symbol. Link guides to the relevant methods and reference pages back to worked examples. |
| Python | Keep installation, single-file FASTQ reads, batches and generated Python reference together. Show the supported subset explicitly. |
| Project and support | Troubleshooting by symptom, migration by former API, contributing by change type. Keep handbook generation and release procedures in the maintainer documentation. |

## Getting started

Introduce the library, demonstrate it in a Pixi workspace, then explain the reader operations used in the example. Link to format guides, the GPU workflow and writing.

1. Add BlazeSeq from GitHub with Pixi. Pin the documentation revision and provide the [FASTQ sample](../../tests/test_data/fastq_parser/example.fastq) as a direct download.
2. Run [fastq_stats.mojo](../../examples/fastq_stats.mojo) as a standalone program in the project. Count reads and sum sequence lengths in one pass. Compute the mean after clean EOF.
3. Verify **3 reads, 75 bases, mean length 25 bases**. The three sequences are each 25 bases long.
4. Extend [example checks](../check_examples.py) during implementation. Include unequal lengths yielding a fractional mean, empty input with an undefined mean, and a truncated final read that fails without printing a success summary. Keep these cases in tests and link to Validation and errors for failure behavior.

## Reading and writing chapter

Place this chapter immediately after Getting started. Use FASTQ and BED to demonstrate which operations carry across formats. Keep each page independently usable from a format guide or search result.

| Page | Section sequence | Evidence and reader check |
| --- | --- | --- |
| Views and records | Inspect a borrowed view. Keep selected results. Refill existing storage. Show where FASTQ adds columnar and device batches. | Compare [FASTQ](../../blazeseq/fastq/reader.mojo) and [BED](../../blazeseq/bed/reader.mojo). Ask which value can still be used after the reader advances. Show that calling `next_record()` advances to another row. Use `to_record()` to retain the current BED view. |
| Validation and errors | Distinguish clean EOF from read failure. Compare checked calls with iterator termination. Separate field access from whole-row validation. | Use [the BED example](../../examples/validate_bed.mojo) with a malformed score in an otherwise readable BED6 row. Verify where the failure occurs. Contrast that with a truncated FASTQ record in [the checked loop](../../examples/checked_fastq.mojo). A reader should know whether a reported count is complete and which fields were checked. |
| Writing and compression | Choose a destination. Write a view within its lifetime. Explain gzip selection, flushing and scope exit. Check input and output completion separately. | Trace [the writer example](../../examples/example_fastq_writer.mojo) through [scope exit](../../blazeseq/io/writers.mojo). Verify a successful round trip and an interrupted conversion. Explain why a readable gzip file can contain only part of the input. |

Use the first page to explain when batches help. The task guides own batch sizing, column selection and device lifetimes. The reference owns detailed field rules, method signatures and backend contracts. Move obsolete constructor names to Migration.

## File formats chapter

Give each guide one checked example with expected output, the constraints needed to interpret it, and links to the relevant reader, field accessors and writer. Reuse [checked examples](../../examples/checked_readers.mojo) where appropriate. Link to longer workflows separately.

| Guide | Task | Keep visible |
| --- | --- | --- |
| FASTQ | Inspect a read identifier and length | Four-line records and matching sequence and quality lengths. Link to pairing, batches and GPU guides. |
| FASTA | Count bases in a wrapped sequence | Line endings and when to switch to chunks. |
| FAI | Read a sequence name and indexed length | Reading index metadata alone provides no random access. |
| BED | Calculate interval length | Zero-based, half-open coordinates and the chosen column count. |
| GFF3 | Retrieve a feature ID | One-based inclusive coordinates and where the feature stream ends. |
| GTF | Retrieve a gene ID | One-based inclusive coordinates and the difference between attribute lookup and full validation. |
| Delimited text | Read a column from a table with a header | Single-byte separators and lack of quote handling. |

Review the linked reference alongside each guide. For example, a device batch field needs its units and logical extent documented even when the generated signature already gives its type. Fix gaps in source docstrings and inspect the rendered page.

## Task guides

| Guide | Operation | Completion check |
| --- | --- | --- |
| Filter and compress | Use [a length threshold](../../examples/filter_fastq.mojo) and a scoped gzip writer. | Choose mixed lengths so some reads are excluded. Reopen output and compare retained identifiers after scope exit. |
| Paired reads | Iterate [two mate files](../../examples/paired.mojo) together. | Check pair counts and demonstrate an unmatched final record. Explain when to check identifiers separately. |
| FASTQ batches | Adapt [the batch counter](../../examples/batches.mojo) to the quick-start sample with a limit of two. | Count all three reads across a full and a short batch. |
| Long FASTA sequences | Use [chunks](../../examples/chunks.mojo) to sum sequence length with bounded input storage. | Compare with a known sequence length and verify advancement to the next header. |
| Per-read GC content on the GPU | Transfer sequences and read boundaries, then compute a percentage for each read. | Compare every output with a CPU calculation on the original input. |

### Per-read GC content on the GPU

1. Reuse the quick-start FASTQ. Identify the required GPU environment and show where host parsing ends and device work begins.
2. Select raw sequences with `device_batches[Seq[Encoding.raw]]`. Show the sequence buffer and exclusive end offsets. Leave identifiers and quality scores on the host. See [device reader tests](../../tests/gpu/test_device_reader.mojo).
3. Assign one thread per read. Launch on the transfer stream. Guard against threads beyond the logical record count. The first read begins at zero in each batch. Later reads begin at the previous end offset.
4. Compute 100 times the count of G and C in either case divided by the full read length, including ambiguous bases. State this convention explicitly. Treat a zero-length sequence as undefined if accepted by the reader. Download one percentage per read and synchronize. Compare with an independent checked CPU scan before rounding. The three 25-base reads contain 13, 15 and 18 G or C bases, giving 52%, 60% and 72%. Test unequal lengths, ambiguous bases, mixed case and a short final batch.
5. Link to [Needleman–Wunsch](../../examples/nw_gpu/README.md) for a larger packed DNA example. Keep the introductory workflow focused on data movement and correct consumption. Verify compilation and GPU execution separately during implementation.

## Generated API reference

Organize the reference index around the operations developers use. Start with [package exports](../../blazeseq/__init__.mojo), then follow the signatures and worked examples to include user-facing types defined in submodules. Keep module paths available for direct lookup.

| Group | Details to verify in the generated pages |
| --- | --- |
| Readers | Opening inputs, options, paired and chunked reads, checked calls, iterator behavior, EOF and error types. |
| Views and records | Field units, coordinate conventions, validation timing, borrowing, materialization and reuse. Cover returned attribute and coordinate types. |
| Writers | Destination and compression selection, accepted values, write errors, flushing, scope exit and partial output. |
| FASTQ batches | Column layout, read boundaries, logical lengths, storage reuse and the final short batch. |
| GPU operations | Field selection, encoding constraints, staging, transfer direction, synchronization, buffer lifetime and reuse. |

For each group, review public constructors, overloads, methods and fields used by callers. Include a short example where a signature leaves a consequential choice unclear. Link each task guide to its specific operations. Defer implementation utilities such as parser storage, line policies and compression internals.

Use the [coverage check](../reference.py) to report missing descriptions by qualified declaration and overload. Classify the full generated inventory so already documented symbols receive a technical review too. Require no missing descriptions within the selected scope and retain the existing baseline comparison elsewhere. Check rendered links and accuracy separately. For instance, the declaration of a device buffer alone cannot tell a caller how many elements are valid.

## Performance chapter

| Page | Reader decision | Content and evidence |
| --- | --- | --- |
| Choosing an access pattern | Which operation meets my correctness and memory requirements? | Start with required fields, validation and retention. Compare borrowed, reusable and owned storage. Discuss FASTA chunks, FASTQ batching, gzip workers and GPU transfers. Explain the cost each choice changes and link to measurements where available. |
| Library comparisons | How do implementations perform on my workload? | Group by format, then operation. Separate plain and gzip input, single-thread and parallel runs, selective access and full decoding. Show absolute rates, variability, peak memory where measured, and slower results alongside faster ones. State the tested revisions and date beside each result. |
| Reproducing the results | Can I verify this comparison? | Identify inputs and checksums, hardware, software versions, build flags, storage and cache conditions, thread counts, timed boundaries, warmups, repetitions, commands and raw samples. Define units and byte denominator. Link to a durable reproducibility package. |

### Publication checks

- Match input and observable work. Check output values as well as counts. Document validation and ownership differences. Separate materially different workloads in the results. For GPU tests, identify whether timing includes staging, transfer, synchronization and kernel execution.
- The [FASTQ harness](../../benchmark/README.md) provides a starting point for external comparisons. The [historical FASTA table](../../benchmark/results/benchmark_results_fasta.md) alone lacks the environment and workload details needed for a current claim. Verify provenance or rerun against the target revision before publication.
- The [reader audit](../../benchmark/readers/README.md) compares BlazeSeq revisions. Use it for internal tradeoffs and regression history. Keep generic TSV measurements in the underlying report.
- Keep external experiments out of tree. Publish only verified summaries with durable links to supporting evidence. Preserve the tested versions when updating the website.

## Python and project support

| Page | Task and verification |
| --- | --- |
| Python FASTQ guide | Select a wheel matching the documentation version. Inspect single reads and count batches with the same sample. Verify three records in both paths. |
| Python reference | Check generated signatures against the installed wheel and link to tested examples. Identify the supported FASTQ subset. |
| Troubleshooting | Start from a symptom, give a diagnostic check and show how to confirm recovery. Prioritize early termination, partial output, missing wheels and unavailable devices. |
| Migration | Map former calls to current operations. Flag changes in ownership, error handling and completion. Link each replacement to the appropriate version of the reference. |
| Contributing | Route fixes to guide source, examples or docstrings. Link to the maintainer checklist and verify the preview and checks before review. |

## Editorial checks before drafting

Use the same architecture for stable and development, initially with identical content. Keep readers on their selected version. Reuse tested example sources and link to authoritative explanations. Preserve existing routes and anchors or provide redirects when splitting pages.

Test the map with three journeys. A BED user should reach coordinate and validation rules directly. A FASTQ user should be able to decide whether to retain a record, process a batch or transfer a column. A writer should be able to determine whether a gzip output is complete after an input failure.
