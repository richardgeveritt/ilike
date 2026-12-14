# Suggest the package version an .ilike file was written for

For a file without a version line, suggests the version of ilike that
was current when the file was last modified (from the dates in
[`ilike_versions`](https://richardgeveritt.github.io/ilike/reference/ilike_versions.md)),
and lists the versions current between its creation (where the system
records it) and its last modification.

## Usage

``` r
recommend_ilike_version(filename)
```

## Arguments

- filename:

  The .ilike file.

## Value

A list with `version` (the suggestion), `versions` (every version
current while the file was written), `created` and `modified` (times;
`created` is NA where the system does not record it) and `reason` (a
sentence explaining the suggestion).
