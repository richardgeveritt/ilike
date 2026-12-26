# Parse .ilike file to give a compiled ilike "recipe".

Parse .ilike file to give a compiled ilike "recipe".

## Usage

``` r
compile(
  filenames,
  constants = list(),
  R_functions = FALSE,
  external_packages = c(),
  julia_bin_dir = "",
  julia_required_libraries = c(),
  verify_cpp_function_types = FALSE,
  keep_temporary_recipe_code = FALSE,
  nesting_level = 1,
  print_block_ends = FALSE,
  model_parameter_list
)
```

## Arguments

- filenames:

  The name (and path) of the .ilike files containing the recipe, stored
  in a vector if there is more than one. A file may name the version of
  ilike it was written for with the line `// ilike-version: a.b.c.d`; it
  is then converted to this version first
  ([`convert_ilike_version`](https://richardgeveritt.github.io/ilike/reference/convert_ilike_version.md)).
  A file without one is read as written for this version.

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- R_functions:

  (optional) If TRUE, returns R functions. If FALSE, returns C++
  functions.

- external_packages:

  (optional) A vector of names of other R packages the functions rely
  on.

- julia_bin_dir:

  (optional) The directory containing the Julia bin file - only needed
  if Julia functions are used.

- julia_required_libraries:

  (optional) Vector of strings, each of which is a Julia package that
  will be installed and loaded.

- verify_cpp_function_types:

  (optional) If TRUE, check the types of the parameters of user-defined
  .cpp functions. If FALSE (default), types are not checked.

- keep_temporary_recipe_code:

  (optional) If FALSE (default), the .cpp file generated for compilation
  is deleted. If TRUE, this file is kept, in R's temporary folder
  (tempdir()), and a message gives its path.

- nesting_level:

  (optional) The level of nesting of the current call to compile. A user
  should always use the default of 1.

- print_block_ends:

  (optional) If TRUE, print the end of each block of code. If FALSE
  (default), do not print the end of each block of code.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

A list containing the recipe.
