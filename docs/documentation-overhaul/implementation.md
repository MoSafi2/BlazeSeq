# BlazeSeq documentation delivery plan

This is the proposed implementation sequence for the [documentation brief](../documentation-overhaul.md). The repository inspection covered the reader modernization branch at `eeb69c2c`. Recheck the target revision before implementation so examples describe the code being published.

## 1. Establish the baseline

Start from a clean checkout. The [Pixi task](../../pixi.toml) runs Modo, installs website dependencies, adapts Markdown and builds Astro. The [Modo configuration](../../modo.yaml) removes several compiler metadata fields, disables doctests and points source links to main. The [site adapter](../site/scripts/add-frontmatter.mjs) rewrites module links and headings. Test these behaviors before changing them.

- Run `pixi run -e docs docs`. Record warnings, broken links, existing routes and anchors, and the API pages present in the clean output. Compare the output with public imports, including submodules and GPU APIs. Keep missing documentation in a reviewed list keyed by symbol, language and issue.
- Inventory the root and Python READMEs, examples index, benchmark reports, changelog, migration notes and [documentation backlog](../TODO.md). Assign each topic one maintained home. Keep historical reports dated and separate from current recommendations.
- Verify the supported Mojo installation route from an empty project outside the checkout. Record compatible compiler and package versions. If the release lacks the new APIs, test a pinned source dependency and identify it as a preview. Verify Python separately using a matching wheel in a clean environment.

**Exit check.** Save a reproducible build report, a map from old links to intended destinations and the commands that worked. Do not promise an installation method based on a recipe alone.

## 2. Prove the FASTQ workflow

Use the [checked example](../../examples/checked_fastq.mojo) and bundled sample as the first complete journey. Run it from the checkout with the following command.

```sh
pixi run mojo run -I . examples/checked_fastq.mojo tests/test_data/fastq_parser/example.fastq
```

Give the independent project the same small input and a sample program that uses its installed dependency. Compare the three IDs and lengths against the fixture. Show a malformed record and demonstrate that a checked read reports failure. Explain why a view must be consumed before advancing.

Generate the example block from source for the site and synchronize marked blocks in GitHub Markdown. Link the guide to the generated `FastqReader.next_view()` entry and back. Prototype the Python equivalent using the wheel and verify the corresponding reader entry.

**Exit check.** A new user can complete either path without relying on an undeclared file or local import. An intentional edit to a copied example is detected. Test the reference generator on this small case before expanding it.

## 3. Build the scientific site

Use the [selected mockup](scientific.png) to style the homepage, FASTQ guide and reference entry in [Starlight](../site/astro.config.mjs). Keep both quick starts visible. Use a labeled record diagram with an equivalent text explanation. Add a compact format sidebar, page outline, search, version indicator and links between guides and APIs.

Build the same pages under the existing Pages base and a nested development base early. Check navigation, images, search indexes and copied links in both. Use the committed npm lockfile for reproducible builds and keep generated pages separate from authored content.

**Exit check.** Find FASTQ by format, task and symbol. Repeat with a keyboard, at phone width, with enlarged text and in both themes. Verify focus, contrast and long signatures. Only code and wide tables should need local horizontal scrolling.

## 4. Expand the generated reference

This phase and phase 3 can proceed independently after phase 2. Keep the public import, defining module, language, category, coverage tier and destination together in a generated index with reviewed exceptions.

- **Mojo.** Preserve raw compiler JSON. Give Modo a compatibility copy. Extend the existing adapter first. If it loses overloads, ownership annotations or public aliases, render the affected entries from the raw metadata. Keep descriptions in source docstrings.
- **Python.** Read [type stubs](../../python/blazeseq/__init__.pyi) and [source](../../python/blazeseq/__init__.py) statically so the website build does not depend on loading a native extension. Compare documented names and examples against an installed wheel.
- **Both.** Give each public symbol one canonical entry per language and version. Resolve aliases, preserve old URLs where possible and link to source at the exact revision. Review the comprehensive tier for examples, failure modes, ownership and relevant performance notes.

**Exit check.** Reconcile each public export against the index. Check representative overloads, re-exports, GPU transfers and Python protocols manually. Searching for a public import and following a guide link should land on the same entry.

## 5. Complete the guides and entry points

After phases 3 and 4, use the working FASTQ page as a pattern. Give each format a small valid input, expected result, checked read, supported writing options, limitations and a failure case. Check the behavior against the target revision.

| Area | Cases to cover |
| --- | --- |
| FASTQ | Paired reads, batches, checked errors, quality schemas and compressed input |
| FASTA and FAI | Chunked sequences, index fields and boundaries |
| BED and delimited | Column widths, empty fields, headers and custom separators |
| GFF3 and GTF | Attribute syntax, selective access, validation and materialization |
| Shared guides | Borrowed and owned data, reuse, iteration diagnostics, malformed input, partial writes and compression |
| Advanced | Memory budgets, gzip workers, GPU requirements, staging and transfer ownership |
| Python | Wheels, records, batches, exceptions and current FASTQ scope |

Update the examples index, migration guide and troubleshooting pages. Rewrite the root README last so its links resolve. Update Python package links, contribution instructions, acknowledgements and verified citation details. Use benchmark highlights only where the workload, hardware, revision and method can be traced. Keep prior out-of-tree comparisons external.

**Exit check.** Follow both READMEs from fresh environments. Verify each supported format has a discoverable working example. Test old guide links and anchors, including the former shared reading page. Check that migration examples clearly distinguish old and current APIs.

## 6. Enforce quality in pull requests

Introduce checks as their content lands, then consolidate them in the [existing CI workflow](../../.github/workflows/run-tests.yml). Provide a matching local Pixi task and a short contributor guide.

- Build from clean inputs. Check internal destinations, fragments, redirects, assets, generated indexes and README synchronization. Report external link failures separately so temporary outages do not block merges.
- Run complete Mojo examples through Pixi and Python examples against a built wheel. Compare expected output and failure behavior. Label partial snippets. Use the existing GPU cross-compilation check and record hardware execution separately. If no GPU runner is available, mark runtime verification outstanding.
- Compare missing documentation by symbol against the reviewed baseline. Reject new gaps even if an unrelated gap was fixed. Remove resolved entries so they cannot regress silently.

**Exit check.** In isolated changes, break one link, change one expected result, introduce one undocumented export and cause one build failure. Confirm each blocks the check. Restore valid inputs and demonstrate a passing build with an unchanged historical gap.

## 7. Rehearse release and publish

Extend the [Pages workflow](../../.github/workflows/docs.yml). Keep the stable site at `/BlazeSeq/` to preserve incoming links and build Development at `/BlazeSeq/dev/`. Package both trees in a single deployment. Build a preview artifact before changing production.

1. **Bootstrap.** Until the upcoming release, build both sites from the same main commit with separate base paths and a preview notice. Existing older tags must not select an outdated stable site.
2. **Release.** Confirm which event actually publishes a stable BlazeSeq release. Record the first qualifying release explicitly. Ignore drafts and prereleases. If the release lands before rollout, use that release immediately. Pin source links and builds to immutable revisions.
3. **Ongoing updates.** Resolve both target revisions before each deployment. A main update advances only Development. A stable release advances Stable. Preserve the active page on version switches when available and provide an explicit fallback when it is missing. Keep search results scoped to the selected version.
4. **Recovery.** Reject incomplete bundles. Retain the last successful pair of revisions and deployment artifact for rollback. Serialize deployments so a stale build cannot replace a newer release.

**Exit check.** Rehearse the initial mirror, a prerelease, a stable release and a subsequent main change. Verify the stable content stays pinned, source links match, and both sites work from their final paths. Restore the prior bundle in preview. After authorized deployment, repeat the navigation and quick-start checks on the live site.
