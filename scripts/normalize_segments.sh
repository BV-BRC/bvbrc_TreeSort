#!/bin/bash

# Standardize Influenza segment names in the header lines of a FASTA input file
# and write the modified contents to stdout. Note that the segment names must be 
# inside pipe (|) characters.
#
# Replacements:
# - M1, M2, and MP will be replaced with M
# - NS1, NS2, and NEP will be replaced with NS
#
# Usage: ./normalize_segments.sh input.fasta

set -euo pipefail

# Validate the command-line argument.
if [[ $# -ne 1 ]]; then
    echo "Usage: $0 <input.fasta>" >&2
    exit 1
fi

input="$1"

if [[ ! -f "$input" || ! -r "$input" ]]; then
    echo "Cannot read file: $input" >&2
    exit 1
fi

awk '
BEGIN {
    FS = OFS = "|"

    # Alternate segment names.
    lookup["M1"]  = "M"
    lookup["M2"]  = "M"
    lookup["MP"]  = "M"

    lookup["NS1"] = "NS"
    lookup["NS2"] = "NS"
    lookup["NEP"] = "NS"
}

# Only process FASTA header lines.
/^>/ {
    for (i = 2; i < NF; i++) {

        # Trim whitespace and normalize case for lookup.
        segment = $i
        gsub(/^[[:space:]]+|[[:space:]]+$/, "", segment)
        segment = toupper(segment)

        # Replace recognized alternate segment names.
        if (segment in lookup) {
            $i = lookup[segment]
        }
    }
}

# Output every line, including unmodified sequence lines.
{ print }
' "$input"
