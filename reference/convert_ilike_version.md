# Convert .ilike files between versions of the package

Rewrites .ilike files written for one version of the package in the form
another version reads. A file names the version it was written for with
the line `// ilike-version: a.b.c.d`;
[`compile`](https://richardgeveritt.github.io/ilike/reference/compile.md)
calls this conversion on every file it reads, so files written for older
versions keep working.

## Usage

``` r
convert_ilike_version(
  filenames,
  from = NULL,
  to = current_ilike_version(),
  output = NULL,
  overwrite = FALSE
)
```

## Arguments

- filenames:

  The .ilike files.

- from:

  (optional) The version the files were written for. By default, the
  version each file names; a file that names none is an error (see
  [`recommend_ilike_version`](https://richardgeveritt.github.io/ilike/reference/recommend_ilike_version.md)).

- to:

  (optional) The version to convert to; by default this ilike's version.

- output:

  (optional) Names of the files to write, one per input. If not given,
  nothing is written.

- overwrite:

  (optional) If TRUE, existing output files are replaced.

## Value

Invisibly, a list with the converted lines of each file (with the
version line set to `to`).
