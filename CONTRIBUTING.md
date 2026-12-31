# Contributing to sdarr

Thank you for your interest in sdarr. Reports of errors, questions, and
suggestions are welcome.

## Reporting an error

Please open an [issue](https://github.com/soylentOrange/sdarr/issues)
and use the template for bug reports. It asks for the version of sdarr,
the code, and the result.

Issues are public. **Do not upload confidential test data or reference
data of ASTM**, which is protected by copyright. In many cases, a
synthetic test record created by
[`synthesize_test_data()`](https://soylentorange.github.io/sdarr/reference/synthesize_test_data.md)
or
[`synthesize_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/synthesize_ramberg_osgood.md)
shows the same problem.

## Asking a question

Questions on using sdarr can be asked in an issue as well. The
[articles](https://soylentorange.github.io/sdarr/) cover the validation,
the estimation of the yield point, and material parameters for finite
element analysis.

## Suggesting a change

Please open an issue before working on a larger change. For a pull
request:

- [Fork](https://docs.github.com/en/pull-requests/collaborating-with-pull-requests/working-with-forks/fork-a-repo)
  the repository and create a branch from `main` in your fork.
- Keep the pull request limited to one topic.
- Add a test for each change of the code and run `devtools::test()` and
  `devtools::check()`.
- Edit the roxygen2 comments and not the files in `man/`, then run
  `devtools::document()`.
- Edit `README.Rmd` and not `README.md`.
- Add an entry to `NEWS.md`.

[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
follows ASTM E3076. Changes that affect its results need a reference to
the standard. Extensions that are not part of the standard have to be
switched off by default and have to be mentioned in the report.

Contributions are published under the [MIT
license](https://github.com/soylentOrange/sdarr/blob/main/LICENSE.md) of
the package.
