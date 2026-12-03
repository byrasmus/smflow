# Changes and releases

## Routine changes

Start a short-lived branch from `origin/main`. Use focused commits so Git can
show which change introduced a behavior. Keep unrelated work on separate
branches. Open a pull request when the change and its verification are ready.
Use a draft when feedback would help before then.

Run the relevant checks locally before asking for review. The required
GitHub checks cover native and R tests, executable documentation and examples,
and release review evidence. They run when a pull request to `main` is ready
for review, and on every push to it after that. Drafts run only the release
review check.
Merges reuse the checks from the current base. A merge that changes compiled
code only refreshes the build cache that new pull requests start from.
Request a manual run when you need a new verification of a released commit. See
the [contributor guide](../CONTRIBUTING.md) for commands, portability, and
benchmark parity.

GitHub requires a pull request, passing checks on the current base, and
resolved conversations. The rules also apply to administrators. The
maintainer can merge their own pull request once these conditions are met.
Agents may merge the maintainer's pull requests under the same conditions.
The maintainer approves the merge of every pull request from another
contributor. See [AGENTS.md](../AGENTS.md).
Use a merge commit to land the pull request. This preserves the reviewed commits
and lets the benchmark check trace evidence to the exact measured revision.

## Prepare a release

When a coherent set of user-facing changes is ready for distribution, use a
`release/vX.Y.Z` branch and a dedicated pull request.

1. Choose a version based on the public API change. Use a patch for compatible
   fixes, a minor for compatible additions, and document any breaking change
   explicitly. Update the CMake project version, `CITATION.cff`, the R package
   `DESCRIPTION`, and the versions of any other shipping frontends together.
   The versioned C interface has a separate ABI contract. The teaching
   package `disabilityhazards` has its own example version.
2. Rename the development section of `frontends/r/NEWS.md` to the new version
   and describe user-visible changes and migration steps. Review the
   install path, executable examples, documentation links, and screenshots.
3. Check version alignment with
   `Rscript --vanilla tests/release/check-version.R vX.Y.Z`. Run the native
   tests and C/C++ examples, build a clean R tarball, and run
   `R CMD check --as-cran` on it. Run the documentation workflow and the
   platform matrix. Include the sanitizer jobs for changes to native code.
   Record the results in `frontends/r/cran-comments.md`. Build the pkgdown
   site locally with `pkgdown::build_site("frontends/r", install = FALSE)` and
   run `Rscript --vanilla tests/docs/check-site.R frontends/r/docs`.
   For performance changes, record paired measurements and numerical parity
   as described in the [benchmark protocol](benchmark.md).
4. Have a separate agent review the exact release diff and test evidence.
   Record its findings in the pull request. Fill the `Agent reviewer`,
   `Reviewed commit`, and `Agent verdict` fields in the description after
   the review passes. CI checks the review record against the current
   commit. The maintainer verifies the review came from a separate agent,
   resolves findings, and requests a fresh review after changes.
5. Deploy pkgdown from the resulting commit on `main`. Run the
   [release workflow](../.github/workflows/release.yaml) on `main` with the new
   version. It builds the source package and checks it with
   `R CMD check --as-cran`. Run it again with `publish` to create the annotated
   `vX.Y.Z` tag on that commit and a GitHub release with the checked package
   and the matching NEWS section. Verify the tag, release notes, source
   download, and documentation in the public repository. Keep published tags
   fixed.
6. For CRAN, the maintainer uploads the package file from the GitHub release
   at <https://cran.r-project.org/submit.html> with the text of
   `frontends/r/cran-comments.md`, and confirms the email from CRAN. CRAN
   accepts submissions from the maintainer only, so the workflow stops before
   this step.
