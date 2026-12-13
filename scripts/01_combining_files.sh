#!/bin/bash
# Usage: bash scripts/01_prepare_data.sh [input_dir] [output_fasta]
input_dir="${1:-sequences_by_outlet}"
output="${2:-data/all_sequences.fasta}"

mkdir -p "$(dirname "$output")"
: > "$output"

for outlet_dir in "$input_dir"/outlet_*/
do
    outlet=$(basename "$outlet_dir")

    for fasta_file in "$outlet_dir"*.fasta
    do
        [ -e "$fasta_file" ] || continue   # skip if no .fasta files

        # Prefix each header with the outlet name
        awk -v outlet="$outlet" '
            /^>/ { print ">" outlet "|" substr($0, 2); next }
            { print }
        ' "$fasta_file" >> "$output"
    done
done

echo "Sequences written: $(grep -c '>' "$output")"
