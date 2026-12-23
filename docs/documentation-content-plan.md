# BlazeSeq documentation content strategy

Present BlazeSeq as a high-performance bioinformatics I/O layer for Mojo. Help readers choose a way to move data, understand its costs and know whether a result is complete. Keep prose direct and technical.

## In scope

- Survey how comparable libraries explain I/O behavior before rewriting more content.
- Study how projects introduce themselves across the repository, landing page, overview, installation and quick starts. See the [entry page survey](documentation-overhaul/entry-survey.md).
- Develop the content before drafting prose. Give each page, section, example and figure a specific purpose and a clear home. Revise and review the result in separate passes.
- Use those findings to set an editorial standard for the README, guides, examples and generated reference.
- The first milestone is approved. Limit this pass to the three introductory surfaces and their supporting examples, navigation and checks.

## Product positioning

Position BlazeSeq as a unified, high-performance bioinformatics I/O layer for Mojo. Lead with the reader operations shared across formats. Use FASTQ to show how the same reader extends from views and owned records to columnar batches and GPU transfers. Introduce writing as a core capability through plain and gzip output. Use the [approved positioning](documentation-overhaul/positioning.md) to guide each surface’s wording.

## Content map

Place the shared programming model immediately after Getting started and before File formats. The [content map](documentation-overhaul/content-map.md) assigns each reader task a primary home and outlines the shared model. Assume basic Mojo and bioinformatics knowledge. Keep Python in its own section.

Keep format guides concise and operational. Show a common task, its expected result and the limits that affect correctness. Link directly to the generated reference for detailed behavior. Verify that the destination explains the behavior before removing detail from a guide.

Fully document the primary user-facing API first. Include readers, writers, views, records, batches, GPU operations and the supporting types needed to use them. Track lower-level utility gaps separately and defer their full treatment.

The performance chapter covers both practical optimization and reproducible comparisons with other libraries. Separate guidance from dated measurements. Keep external comparison workspaces out of tree.

Teach GPU support by computing per-read GC content on the quick-start FASTQ. Transfer sequences and read boundaries, launch a small Mojo kernel and compare the percentages with a CPU calculation. Link advanced topics from the guide.

## Entry architecture

**Use a landing page and one Getting started page.** Combine the overview and quick start. Preserve the scientific visual identity and the [separate landing page](documentation-overhaul/entry-survey.md#pixi-and-the-case-for-a-separate-landing-page).

| Page | Job |
| --- | --- |
| Landing page | Help visitors evaluate BlazeSeq as a Mojo I/O layer. Show its scope and a representative operation without a documentation sidebar. |
| Getting started | Introduce the common API, add BlazeSeq as a Pixi GitHub dependency and compute FASTQ statistics. Explain the checked loop, record lifetimes, batches and output. |

## Preliminary survey

| Source | Useful practice | Possible application to BlazeSeq |
| --- | --- | --- |
| [seq_io FASTQ reader](https://docs.rs/seq_io/latest/seq_io/fastq/struct.Reader.html#method.records) | Describes the cost of returning an owned record beside the method. | Identify which calls borrow, copy or reuse storage. |
| [Rust csv reader](https://docs.rs/csv/latest/csv/struct.Reader.html#method.read_byte_record) | Explains why the caller supplies a reusable destination. | Show where allocations occur and what reuse can save. |
| [Needletail sequence record](https://docs.rs/needletail/latest/needletail/parser/struct.SequenceRecord.html#method.seq) | Specifies what happens to line endings for each format. | Document exact output bytes and when input is transformed. |
| [Noodles VCF changelog](https://docs.rs/crate/noodles-vcf/latest/source/CHANGELOG.md) | Distinguishes lazy records from parsed record buffers. | Identify which fields have been checked at each stage. |

## Editorial process

**Architecture first, then a complete blueprint.** Establish the structure of the whole documentation set. Work through each chapter to build the full blueprint before drafting prose. Review the intended purpose and evidence for each section separately from the wording.

Start with the task the reader needs to perform, following [GOV.UK’s guidance on user needs](https://www.gov.uk/guidance/content-design/user-needs). Use [Diátaxis](https://diataxis.fr/) to distinguish learning a workflow, solving a task, understanding a concept and looking up an API.

1. Inventory the current draft. Identify gaps, repetition, unverified claims and material to keep, move, combine or remove.
2. Map reader tasks to pages. For each page specify the audience, entry point, goal, what belongs elsewhere and where the reader goes next.
3. Outline each section before drafting. Assign it a question, a technical claim and evidence from source, tests, a runnable example or a reproducible measurement. Omit sections with no job.
4. Draft one connected workflow. Review it for accuracy, structure and clarity in separate passes. Run the example and check the result against the stated goal.
5. Review the README, landing page and Getting started page together with the user. Pause for feedback before expanding the rewrite. Revise the pilot and check for duplicate explanations and unnecessary words across the whole site.

## Landing page direction

**Use a code-led opening.** Keep the scientific masthead, project introduction and actions on the left, and a Mojo example on the right. Only the upper layout of the [second concept](documentation-overhaul/landing-layout.png) is a reference. Its filter example, diagram and lower sections are rejected. The [generation prompt](documentation-overhaul/landing-layout.txt) records the original exploration.

**Show one FASTQ input through four tabs.** Views, Records, Batches and GPU each demonstrate a distinct use of the same reader. See the [panel outline](documentation-overhaul/content-map.md#landing-page-code-panel). Keep the shared operations and FASTQ-specific extensions clearly distinguished.

**Follow the code panel with Supported formats and Main features.** Use the [revised Option 1 mockup](documentation-overhaul/landing-features.png) for layout. Use the approved copy below in place of the mockup’s feature text. Identify batches and GPU support as FASTQ capabilities in the code panel and format table.

| Unified reader API | High-throughput parsing | GPU support |
| --- | --- | --- |
| Work with borrowed views, owned records and batches through a consistent API. | SIMD-accelerated scanning, reusable buffers and parallel gzip decompression. | Transfer selected FASTQ fields to the GPU for custom Mojo kernels. |

**Keep measurements on a dedicated performance page.** Generic delimited reader measurements belong in the benchmark report. They cannot establish performance for any particular bioinformatics format.

## First review

Review the three introductory surfaces together before continuing. Check the code snippets against source and the expected quick-start output in a fresh Pixi workspace using the GitHub dependency. Preserve the approved feature copy. Review the remaining wording, layout and navigation in context.
