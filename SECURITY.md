# Security Policy

## Scope

`smflow` executes compiled C++17 code, optional runtime-compiled kernels, an
optional C ABI shared library, and optional OpenCL GPU kernels. Reports
involving memory safety (out-of-bounds access, use-after-free, integer
overflow), unsafe code generation in `sm_r()` / `sm_cpp()`, or boundary
validation failures in the C ABI or R bindings are treated as security-relevant
issues.

## Supported Versions

Security fixes are applied to the `main` branch and the latest release.

## Reporting a Vulnerability

Report suspected vulnerabilities privately on GitHub. If the repository
offers **Report a vulnerability** under **Security → Advisories**, use that
form. Otherwise, open a [GitHub issue](https://github.com/byrasmus/smflow/issues)
asking the maintainer for a private reporting channel. Keep vulnerability
details, logs, and reproductions out of the issue.

In the private report, include a minimal reproduction (input data, model specification, or C/R snippet),
your platform and compiler version, and the observed crash or sanitizer output
(e.g. ASan/UBSan). You will receive an acknowledgement as soon as possible.
