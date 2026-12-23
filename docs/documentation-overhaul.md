# BlazeSeq documentation overhaul

Modernize the full BlazeSeq documentation so readers can move from discovering the library to using it and looking up API details.

## In scope

- Rewrite the project README.
- Overhaul automatic API documentation and how it is generated.
- Redesign the documentation website and review the rest of the documentation.

## Audience

**Bioinformaticians with basic Mojo knowledge come first.** Guide them through installation and a complete scientific workflow, even if they are still new to the language.

Experienced developers are a secondary audience. Give them direct access to recipes and API details so they can skip the introductory material.

## Teaching approach

Assume readers know basic Mojo syntax and concepts. Focus explanations on BlazeSeq behavior, such as when a reader invalidates a borrowed view and how to keep a record.

## Getting started

Give two Mojo paths equal prominence. Each should stand on its own and show the expected result.

- **Try BlazeSeq.** Run a bundled example with sample data from a repository checkout.
- **Start a project.** Set up an independent project, add BlazeSeq and process a FASTQ file. Verify the installation steps in a clean environment before publishing.

## Language coverage

**Lead with Mojo and give Python its own section.** Include Python wheel installation, FASTQ tutorials, recipes and an API reference. Make the FASTQ scope clear at the entry point. Link directly to the section from Python package metadata and the package README so Python users can skip Mojo setup.

## Website design

**Give BlazeSeq a consistent visual identity across the whole site.** Customize the homepage, typography, navigation, code blocks and generated API pages. Carry the design through light and dark themes. Retain Astro Starlight where its built-in features fit.

**Use the scientific handbook style throughout.** Pair navy serif headings with clear sans-serif navigation, teal links, thin rules, a compact format sidebar and readable code listings. Use figures to explain the data readers actually handle.

![Scientific homepage concept with a format sidebar, serif heading and light code listing](documentation-overhaul/scientific.png)

The [generated concept](documentation-overhaul/scientific-prompt.txt) illustrates layout and typography. The logo, example code and alignment figure are placeholders. An annotated FASTQ record would show what the library reads without suggesting it performs alignment.

## Website navigation

Let readers start with a format or a task. Explain shared concepts once and link to them from format pages and recipes.

| Section | Contents |
| --- | --- |
| Getting started | Installation, bundled demo and independent project |
| File formats | Separate pages for FASTQ, FASTA, FAI, BED, GFF3, GTF and delimited files |
| Core concepts | Views, ownership, validation and error handling |
| How-to guides | Reading compressed files, writing records and filtering reads |
| Advanced usage | Performance tuning, memory reuse and GPU workflows |
| Python | Installation, FASTQ workflows and Python reference |
| API reference | Generated module, type and function documentation |

## GitHub README

**Make it a project showcase and a practical quick start.** Readers should be able to evaluate BlazeSeq, install it and run a useful example on GitHub. Put detailed workflows, tuning and migration instructions on the website.

1. Introduce BlazeSeq with its logo, tagline and badges.
2. Explain what makes it useful and show representative benchmark results linked to reproducible methods.
3. Summarize format support in a compact table.
4. Include Mojo and Python installation steps and short runnable examples.
5. Link directly to guides and API references.
6. Point readers to contribution guidance, citation information, acknowledgements and the license.

## Generated API reference

**Organize the reference by what users do.** Group public symbols by function, show the recommended import and link to the defining module for the selected version. For example, a reader following the FASTQ guide should find `FastqReader` under readers, see `from blazeseq import FastqReader` and be able to inspect `blazeseq.fastq.reader`. Search and guide links should reach the same entry.

**Start with two levels of detail.** Give commonly used Mojo and Python APIs full entries with examples, errors, ownership, performance notes and related guides where relevant. Keep lower-level public entries concise. Both levels should explain the signature, behavior and any constraints needed for correct use.

| First pass | Coverage |
| --- | --- |
| Comprehensive | All format readers and writers, delimited reader, records and views, paired FASTQ readers and batches, GPU staging and transfers, and the full public Python API |
| Concise | Lower-level Mojo I/O backends, buffering utilities, compression primitives, supporting traits and configuration types, auxiliary enums, constants and helpers |

## Publishing and versions

**Stable is the default.** Provide a visible switch between Stable and Development. Development follows `main`.

| Phase | Stable | Development |
| --- | --- | --- |
| Until the upcoming release | Mirror Development from the same commit on each publish. Label the content as a preview of the upcoming release. | Current `main` |
| From the upcoming release onward | Use the latest published stable release. Keep it unchanged when `main` advances. | Current `main` |

Show the revision or release behind each version. During the preview, avoid implying that existing packages contain unreleased APIs. Verify the transition with a release followed by a change on `main`.

## Code examples

Use tested Mojo and Python files as the source for complete examples across the README, guides and API reference. Check that published examples match those files. Write short snippets inline to explain one concept and label any omitted setup.

## Documentation checks

**Block correctness failures and raise coverage over time.** Pull requests must pass the documentation build, internal link checks and runnable examples. Require documentation for new public APIs. Report existing gaps against a baseline and close them progressively.

Verify the checks with a broken internal link, a failing example and a new undocumented public symbol. Each should fail independently. An unchanged gap on the baseline should appear in the report without blocking a merge.

## Implementation plan

Start with one FASTQ workflow that proves the examples, reference and site work together. Use it as the template for the other formats. The [phased delivery plan](documentation-overhaul/implementation.md) lists dependencies, files, checks and release safeguards.

| Phase | Result | Evidence |
| --- | --- | --- |
| 1. Establish the baseline | Inventory existing links, public APIs and installation paths | Clean build report and verified installation commands |
| 2. Prove the FASTQ workflow | Both quick starts reach a tested guide and generated reference | Same sample output from both paths and a Python wheel check |
| 3. Build the scientific site | Shared layout, accessible navigation and search | Desktop and mobile walkthroughs in both themes |
| 4. Expand the reference | Functional Mojo and Python indexes with tiered coverage | Public symbol report and working import and source links |
| 5. Complete the content | Format pages, recipes, README files and migration guidance | Examples run and old links still reach the right content |
| 6. Enforce quality | Pull requests check builds, links, examples and new APIs | Controlled failures demonstrate each check |
| 7. Publish both versions | Stable and Development launch together, then diverge on release | Rehearsed release, subsequent main build and rollback |

## Open questions

No product decisions remain open. Verify package availability, the release trigger and GPU test access before making claims about them.
