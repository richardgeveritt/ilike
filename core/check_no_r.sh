#!/bin/sh
# Shows that a build of the core has nothing of R in it:
#   sh check_no_r.sh <build folder> <library> <program>
# 1. no header of R's, or of an R package's, was read by any file compiled (from
#    the lists of headers that the compiler wrote, *.o.d);
# 2. neither file asks for a symbol of R's;
# 3. neither loads a library of R's.
# The build itself would mostly fail first (nothing gives it R's headers, and a
# symbol that nothing defines is an error when linking): this also catches a
# machine where R's headers or library happen to be found.
build=$1; library=$2; program=$3; status=0

objects=$(find "$build" -name '*.cpp.o' | wc -l | tr -d ' ')
lists=$(find "$build" -name '*.cpp.o.d' | wc -l | tr -d ' ')
if [ "$objects" -eq 0 ] || [ "$objects" -ne "$lists" ]; then
  echo "FAILED: $objects files compiled, $lists lists of headers (use CMake's Makefiles)"; exit 1
fi
headers=$(find "$build" -name '*.cpp.o.d' -exec cat {} + | tr ' ' '\n' | grep '^/' | sed 's/:$//' | sort -u)
of_r=$(echo "$headers" | grep -E '/(R|S|Rinternals|Rmath|Rdefines|Rembedded|Rinterface|Rversion|Rconfig|Rcpp[A-Za-z]*|cpp11|dqrng[a-z_]*)\.(h|hpp)$|/(R_ext|Rcpp|RcppParallel|cpp11|cli)/')
if [ -n "$of_r" ]; then
  echo "FAILED: headers of R's were read:"; echo "$of_r"; status=1
else
  echo "ok: $objects files compiled, $(echo "$headers" | wc -l | tr -d ' ') headers read, none of R's"
fi

for file in "$library" "$program"; do
  name=$(basename "$file")
  if [ "$(uname)" = Darwin ]; then
    wanted=$(nm -u "$file" | sed 's/^ *_//'); loads=$(otool -L "$file" | tail -n +2)
  else
    wanted=$(nm -D -u "$file" | awk '{ print $NF }'); loads=$(ldd "$file")
  fi
  [ -n "$wanted" ] || { echo "FAILED: nm lists nothing for $name"; status=1; }
  of_r=$(echo "$wanted" | grep -E '^(R_|Rf_|SET_|Rprintf|REprintf|Rvprintf|unif_rand|norm_rand|exp_rand|GetRNGstate|PutRNGstate|INTEGER$|REAL$|LOGICAL$|VECTOR_ELT|STRING_ELT|cli_)|4Rcpp|12RcppParallel')
  if [ -n "$of_r" ]; then
    echo "FAILED: $name asks for symbols of R's:"; echo "$of_r"; status=1
  else
    echo "ok: $name asks for $(echo "$wanted" | wc -l | tr -d ' ') symbols, none of R's"
  fi
  of_r=$(echo "$loads" | grep -E '/lib(R|Rblas|Rlapack)\.|R\.framework/(Versions/[^/]*/)?(R|Resources/lib/)|not found')
  if [ -n "$of_r" ]; then
    echo "FAILED: $name loads:"; echo "$of_r"; status=1
  else
    echo "ok: $name loads $(echo "$loads" | wc -l | tr -d ' ') libraries, none of them R"
  fi
done
exit $status
