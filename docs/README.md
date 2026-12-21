# Maintaining the handbook

Work from the repository root with Pixi. The [contributor checklist](../CONTRIBUTING.md) covers the common commands.

## Build and review

1. Edit pages in [the content tree](site/src/content/docs). The [site configuration](site/astro.config.mjs) controls the sidebar. Preserve existing routes and headings when adding detail.
2. Run `pixi run -e docs docs-check` and `python3 docs/test_handbook.py`. The latter exercises intentional failures on scratch files. The [wheel workflow](../.github/workflows/build-wheels.yml) runs Python examples separately.
3. Check both themes and narrow screens, keyboard navigation, search results and code copying. Check the GitHub dependency in a fresh Pixi workspace. A complete workflow starts at the homepage and ends at a checked result.
4. To preview Development under its real path run `DOCS_BASE=/BlazeSeq/dev pixi run -e docs docs-serve`. The other version must be built separately for switching.

## Reference generation

[build.py](build.py) saves raw Mojo compiler JSON and adapts a separate copy for Modo. The [Markdown adapter](site/scripts/add-frontmatter.mjs) keeps the existing lowercase module routes. [reference.py](reference.py) links top-level imports to these pages. Only edit source docstrings and the generator. Generated Markdown is disposable.

The original build on `eeb69c2c` produced 171 HTML pages, four authored pages and 25.8% Modo coverage. Its format navigation pointed to one reading page. The new guide preserves `reading/`, `writing/`, `device-batches/`, package and module URLs, and the quick-start anchor. See the [migration guide](migration.md) for reader changes. Run `python3 docs/check_examples.py --gpu` on a GPU to verify the GC example. Historical Mojo upgrade reports and benchmark results remain dated records.

[coverage.json](coverage.json) tracks missing summaries by declaration, separately from Modo's more granular parameter warnings. Review differences when changing public symbols. Use `pixi run -e docs docs --baseline` to refresh it after documenting or removing existing gaps. Never add a new undocumented API to make a check green. Check the generated output for overloaded signatures, alias handling and correct sources.

## Publishing and recovery

The [Pages workflow](../.github/workflows/docs.yml) publishes the pair as one artifact. Stable lives at `/BlazeSeq/` and Development at `/BlazeSeq/dev/`. The highest published numeric GitHub release above v0.4 pins Stable. Drafts, prereleases and tag pushes alone do not advance it. During bootstrap both builds use main. If a release predates the new tooling, use the handbook overlay with that release's library sources.

A manual run from main with an empty restore field rebuilds the latest pair. To roll back, supply the successful docs run ID of a retained handbook artifact (30 days). Confirm its revision pair in `versions.json`. A later normal deployment resumes automatic version selection.

After deployment, visit both roots, search for FastqReader, switch versions on its guide, inspect the source revision, then repeat the quick starts. If either version fails, restore the previous pair and inspect the failing job before republishing.
