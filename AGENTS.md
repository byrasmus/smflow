# Working on smflow

Follow [CONTRIBUTING.md](CONTRIBUTING.md) for layer boundaries, numerical
parity, formatting, and testing. [The release process](docs/releasing.md)
defines the Git workflow for people and agents.

- Work from the public repository's `main` on a named branch. Sync with
  `origin/main` before opening a pull request. Never push directly to
  `main` or change protection rules to get a pull request merged.
- Agents may merge the maintainer's own pull requests when they judge that the
  change adds value and breaks nothing. Every check must be green on the commit
  that is merged. Use a merge commit.
- Never merge a pull request from another contributor, or enable auto-merge on
  it, before the maintainer (`byrasmus`) has approved the merge.
- Add a regression test for bug fixes. Use the smallest relevant native or
  R contract test while developing. Run the required checks before requesting
  review. Attach exact commands, results, and any unverified platforms.
- Keep shared algorithms in their owning native layer. Sync the R header
  mirror with `Rscript frontends/r/tools/sync-core.R`. For hot-path changes,
  measure against the base on identical inputs and check numerical parity.
- Update executable examples, help pages, and the bundled agent guide with
  public behavior changes. Add user-visible changes under
  `# smflow (development version)` in R NEWS.
- Use a separate reviewer agent for release pull requests. Give it the diff
  and evidence, ask for findings against the release checklist, and record
  its verdict in the pull request. Do not review your own work or post
  a GitHub approval on behalf of the reviewer.
- Bump the common project and shipping frontend versions together in a
  release pull request, finalize NEWS, and verify the tag. Publish only
  from the merged, verified commit.
