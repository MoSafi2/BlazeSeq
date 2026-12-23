# Leaner BlazeSeq documentation

Help developers read and write bioinformatics files in Mojo with a small set of practical docs. Keep each page focused on a task or decision that users face.

## In scope

- Consolidate the 18 authored handbook pages into four short guides alongside the generated Mojo API reference.
- Keep the landing page and the merged Getting started page. Use Pixi to add BlazeSeq from GitHub.
- Explain ownership, validation and errors where they affect the examples. Keep benchmarks, migration history and contributor instructions in the repository.

## What belongs where

| Section | Reader task |
| --- | --- |
| Getting started | Install BlazeSeq and check the result of a FASTQ scan. |
| Reading and writing | Choose a view or record, handle failures and write a filtered gzip file. |
| File formats | Check compatibility and follow one short example per format on the same page. |
| Batches and GPU | Read FASTQ batches and compute per-read GC content on a GPU. |
| API reference | Look up signatures, fields, ownership, errors and format-specific behavior. |

## Lessons from Biopython SeqIO

The [SeqIO tutorial](https://biopython.org/docs/latest/Tutorial/chapter_seqio.html) teaches operations across formats and covers faster parsing in context. The [format table](https://biopython.org/wiki/SeqIO) lists supported operations with notes. The [API reference](https://biopython.org/docs/latest/api/Bio.SeqIO.html) gives details for individual parsers.

## File formats

Keep the [landing page](site/src/pages/index.astro) table with its existing data and capabilities columns for FASTQ, FASTA, FAI, BED, GFF3 and GTF. Link each format to its example in the guide.

Start the File formats guide with a technical compatibility table for those same six formats. List the reader, write support and important limits. Link each reader to the generated reference.

Below the table, give FASTQ, FASTA, FAI, BED, GFF3 and GTF their own headings on the same page. Link each format name in both tables to its section. Include a short example, expected result and the limits that affect that example. Reuse the [checked reader examples](../examples/checked_readers.mojo) where possible. Keep shared setup and error handling in the introductory guides.

## Out of scope

- Keep Python documentation exclusively in the repository while the bindings mature. Retain the [Python README](../python/README.md), bindings, examples and tests. Remove the Python guide, generated Python reference and links to both from the website.
- A dedicated performance page. Remove its header and sidebar links. Point the landing page’s throughput feature to the relevant reading guidance.
- Delimited text as a documented format. Remove its README entry, guide, sidebar item and handbook example. Keep the underlying reader, tests and generated API entries. This scope change concerns documentation only.

## Existing links

Keep old format links usable when merging pages. The [bundle check](versions.py) and [its test](test_handbook.py) expect the FASTQ route. Verify that readers reach the right section in both site versions.

## Review checks

- Check the README, sidebar and landing links against the four guides and API reference. Verify that every format link reaches the intended section.
- Run the examples and check expected output. Verify GPU execution separately from compilation.
- Update the [reference generator](reference.py), bundle checks and their tests to drop the Python page requirement. Build stable and development. Check links and redirects, confirm the Mojo reference remains accessible and verify that neither site publishes Python documentation.

## Open questions

None.
