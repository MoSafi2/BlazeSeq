# How I/O libraries introduce themselves

This survey supports the [content strategy](../documentation-content-plan.md). The recommendations below describe page responsibilities. They are proposals for review before copywriting.

## What readers encounter first

| Project | First encounter | Where the reader goes next | Lesson for BlazeSeq |
| --- | --- | --- | --- |
| Noodles | The [README](https://github.com/zaeleus/noodles#usage) shows how to select a format dependency and import it. | The [package reference](https://docs.rs/noodles/latest/noodles/) lists modules by format. | Let readers confirm support for a format and find its import directly. Distinguish languages and operations. |
| Samtools and HTSlib | The [homepage](https://www.htslib.org/) distinguishes the library from programs built on it. | [Documentation](https://www.htslib.org/doc/) separates versioned manuals, workflows and specifications. | Define what BlazeSeq does inside a pipeline and what the caller supplies. |
| seq_io | The [crate overview](https://docs.rs/seq_io/latest/seq_io/) connects format limitations to borrowing, buffer growth and sequence lines. | The examples calculate sequence lengths, then the [reader reference](https://docs.rs/seq_io/latest/seq_io/fastq/struct.Reader.html#method.records) explains the cost of ownership. | Use a task that makes the cost of copying visible. State where the fast path stops applying. |
| Rust csv | The [overview](https://docs.rs/csv/latest/csv/) presents the central types and directs readers to a tutorial or cookbook. | The [tutorial](https://docs.rs/csv/latest/csv/tutorial/) sets prerequisites and works through reading, writing and transformations. | Separate the shared programming model from the first executable workflow. |
| Apache Arrow | The [landing page](https://arrow.apache.org/) defines the data representation and the roles of the libraries. | [Getting started](https://arrow.apache.org/docs/python/getstarted.html) constructs a table, persists it and loads it before introducing larger datasets. | Use one recognizable object throughout the example. Introduce storage choices when they affect the task. |
| Polars | The [project homepage](https://pola.rs/) emphasizes workload scale and deployment choices. | [Getting started](https://docs.pola.rs/user-guide/getting-started/) installs the library and demonstrates a write and read with inspectable output. | Adopt a verifiable result. Scope any speed claim to a specific operation and measurement. |

## Pixi and the case for a separate landing page

The [Pixi product page](https://prefix.dev/tools/pixi) introduces the problem, shows concrete commands and links to the docs. [Pixi's documentation home](https://pixi.prefix.dev/latest/) includes search, navigation, highlights and a demonstration. [First Workspace](https://pixi.prefix.dev/latest/first_workspace/) takes a reader from creating a workspace through managing dependencies and running tasks. The short domain [pixi.sh](https://pixi.sh/) leads to the documentation.

BlazeSeq has enough distinct reader decisions to justify two layouts in one site. The product page can answer whether the library fits an existing pipeline. The documentation overview can explain the shared model across formats. Keep one build, visual identity, search system and version selector. The installed Starlight schema supports a sidebar-free splash template and standard documentation pages. Keep existing guide URLs intact.

| Proposed location | Content order | Test of usefulness |
| --- | --- | --- |
| Site root | Library identity, one illustrated I/O path, supported formats and operations, direct links to Overview and Quick start | A visitor can tell whether BlazeSeq supports their file, language and operation without reading a tutorial. |
| Overview, first page under Documentation | Reader and writer roles, record lifetime, validation and error behavior, links to task-specific guidance | A developer can choose between a borrowed view, retained record and reused destination. |
| Quick start | Checkout or independent project, known input, checked count, expected result and one failure | A developer can reproduce a result and recognize incomplete input. |

Use the scientific style on both pages. A useful illustration would show a compressed FASTQ input passing through a reader, the caller's filter and a writer. Label who owns each step. Leave format anatomy to the format guide. Avoid duplicating Pixi's highlights on the overview or adopting its broader ecosystem sections.

## Where the current draft loses the reader

- The [homepage](../site/src/content/docs/index.md) opens with FASTQ anatomy. The target reader already knows the format. The figure belongs in the FASTQ guide if it helps explain field access or validation.
- The [README](../../README.md), homepage and [checkout demo](../site/src/content/docs/try.md) repeat an identifier-printing program. It confirms parsing but includes terminal output per record. It cannot demonstrate parser throughput.
- The [independent project](../site/src/content/docs/install.md) and checkout demo currently use the same source tree. Explain exactly what each path installs and where the user's code lives.
- The [Python guide](../site/src/content/docs/python.md) sends readers to Mojo project setup for sample data. A direct, version-matched fixture would remove this detour.

## Proposed entry architecture

These are independent entry points. A reader arriving from a package registry or a search result should not need to start at the homepage.

| Entry | Reader question | Evidence or action | Leave elsewhere |
| --- | --- | --- | --- |
| GitHub README | Does this library fit my project? | Language and format coverage, working command, one scoped measurement, link to methodology | Full tutorials and tuning |
| Website landing page | What part of my pipeline does BlazeSeq handle? | Show input, reader, application processing and writer. Give equal access to the demo and project setup. Link to formats, Python and reference. | File anatomy and setup details |
| I/O overview | How does data move through my program? | Trace one row through a borrow, optional owned copy and output. Identify when checks occur and when storage can be reused. | Installation commands and exhaustive signatures |
| Try BlazeSeq | Can I process a known input correctly? | A bundled example that counts reads and bases, expected totals, and an error case. Print only the totals. | Benchmark claims and project scaffolding |
| Start a project | Can I use BlazeSeq from my own program? | Pinned dependency, minimal program, input path, expected result and instructions to substitute a real file | Contributor build instructions |
| Python package and guide | Which operations can I use from Python? | Wheel compatibility, direct sample, first FASTQ result and Python API links | Mojo compiler setup |
| Performance guide | What does this operation cost? | Compare equivalent tasks, validation level, compression, input size, hardware, revision and raw results | Unqualified rankings |

## Candidate for the first workflow

Use the [existing counting example](../../examples/biofast_example.mojo) as a candidate. The fixture contains three reads and 75 bases. A successful count gives a clear check without per-record printing. An error in the last record should prevent a final success total. Test that behavior before publishing it.

The overview can extend the example by asking what changes when the application keeps a read after advancing. The performance guide can compare borrowed and owned reads over the same workload. The three-record fixture only establishes correctness.
