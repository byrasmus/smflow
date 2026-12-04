# Changes and releases

## Routine changes

Start a short-lived branch from `origin/main`. Group related changes in one
pull request and keep unrelated work on separate branches. Use focused local
commits. Finish iteration and run the [local checks](../CONTRIBUTING.md#6-verification-before-opening-a-pr)
before pushing a batch or marking a draft ready. Push review fixes together
after verifying them on the current base.

For a ready pull request, GitHub runs the native tests, R package check and
benchmark evidence check in one Ubuntu job. When documentation inputs change,
the documentation check runs the README and skill examples and renders the
notebooks and vignettes. The release review check validates version bumps.
The latest revision must pass the required checks. Drafts and merges to
`main` use no automatic build jobs.

Run the extended checks on the final locally verified revision. Use
`gh workflow run R-CMD-check.yaml --ref BRANCH -f which=compiled` to test
runtime compilation on Ubuntu, macOS and Windows for compiler, kernel or
toolchain changes. Choose `compiled-linux`, `compiled-macos` or
`compiled-windows` to diagnose one runner. Use `-f which=sanitize-native` after
changes to the solvers or planning. It runs the tests that need no R with
AddressSanitizer and UndefinedBehaviorSanitizer.
The `platforms` and `sanitize` runs remain available for release and changes
that need their coverage. Select a single sanitizer test with
`-f which=sanitize -f sanitizer_file=FILE` for diagnosis. On the same commit,
use `gh run rerun RUN_ID --failed` to retry failed jobs. Run the pkgdown
workflow on the feature branch when changing the site setup.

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
   platform matrix, and run the compiled tests on Ubuntu and macOS. Include
   the sanitizer jobs for changes to native code. Record the results in
   `frontends/r/cran-comments.md`. Build the pkgdown site locally with
   `pkgdown::build_site("frontends/r", install = FALSE)` and run
   `Rscript --vanilla tests/docs/check-site.R frontends/r/docs`.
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
