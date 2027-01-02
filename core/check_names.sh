#!/bin/sh
# Holds the C interface against what is written of it in interface_names.txt: its version, the
# functions that the library shows (and that it shows nothing else), and the sizes of its structs.
# So none of these changes unless that file is changed too, and with it the version.
#   sh check_names.sh <library> <check_interface> <folder of ilike_c.h>
library=$1; program=$2; folder=$3
now=$(mktemp) || exit 1
trap 'rm -f "$now"' EXIT
"$program" --version-and-sizes > "$now" || { echo "FAILED: $program does not run"; exit 1; }
if [ "$(uname)" = Darwin ]; then
  nm -gU "$library" | awk '{ print $NF }' | sed 's/^_//'
else
  nm -D --defined-only "$library" | awk '{ print $NF }'
fi | LC_ALL=C sort >> "$now"
if [ "$(grep -c '^ILIKE_API' "$folder/ilike_c.h")" -ne "$(grep -c '^ilike_[a-z_]*$' "$now")" ]; then
  echo "FAILED: the library does not show as many functions as ilike_c.h declares"; exit 1
fi
if diff "$folder/interface_names.txt" "$now"; then
  echo "ok: the library shows the $(grep -c '^ilike_[a-z_]*$' "$now") functions of its interface, and nothing else"
else
  echo "FAILED: the interface is not the one in interface_names.txt. If that is meant: change the version in ilike_c.h (its first number if something that existed changed), and the file."
  exit 1
fi
