#!/usr/bin/env bash

set -o pipefail

usage() {
    cat <<EOF
Usage: $(basename "$0") -p FILE -r FILE [-x INT]

Required arguments:
  -p FILE    Input positions file (one column: position)
             Format: chr_start_end
  -r FILE    Reference genome FASTA

Optional arguments:
  -x INT     Number of tandem copies used to generate
             the artificial reference sequence.
             Default: 3
  -h         Show this help message

Dependencies:
  samtools
  lastz

Output:
  SV_self_alignment.txt
  Individual SV FASTA and LASTZ files

Example:
  $(basename "$0") -p positions.txt -r reference.fa -x 3
EOF
}

# Default parameters
positions_file=""
reference=""
x=3

# Parse arguments
while getopts ":p:r:x:h" opt; do
    case "$opt" in
        p)
            positions_file="$OPTARG"
            ;;
        r)
            reference="$OPTARG"
            ;;
        x)
            x="$OPTARG"
            ;;
        h)
            usage
            exit 0
            ;;
        *)
            usage >&2
            exit 1
            ;;
    esac
done

# Check required arguments
if [[ -z "$positions_file" || -z "$reference" ]]; then
    echo "ERROR: Missing required arguments." >&2
    usage >&2
    exit 1
fi

# Validate x
if ! [[ "$x" =~ ^[0-9]+$ ]] || [[ "$x" =~ ^0+$ ]]; then
    echo "ERROR: -x must be a positive integer." >&2
    exit 1
fi

x=$((10#$x))

# Check input files
if [[ ! -f "$positions_file" ]]; then
    echo "ERROR: Positions file not found: $positions_file" >&2
    exit 1
fi

if [[ ! -f "$reference" ]]; then
    echo "ERROR: Reference FASTA not found: $reference" >&2
    exit 1
fi

# Check dependencies
for cmd in samtools lastz; do
    if ! command -v "$cmd" >/dev/null 2>&1; then
        echo "ERROR: $cmd is not installed or not in PATH." >&2
        exit 1
    fi
done

# Create reference FASTA index if missing
if [[ ! -f "${reference}.fai" ]]; then
    echo "Creating reference FASTA index..."
    samtools faidx "$reference" || exit 1
fi

BASE_DIR="$(pwd)"
COMBINED_OUTPUT="${BASE_DIR}/SV_self_alignment.txt"

# Create combined output with header
printf 'SV\t#score\tname1\tstrand1\tsize1\tzstart1\tend1\tname2\tstrand2\tsize2\tzstart2\tend2\tidentity\tidPct\tcoverage\tcovPct\n' \
    > "$COMBINED_OUTPUT"

echo "========================================"
echo "LASTCNV: SV self-alignment"
echo "========================================"
echo "Positions file : $positions_file"
echo "Reference FASTA: $reference"
echo "Tandem copies  : $x"
echo "Output         : $COMBINED_OUTPUT"
echo "========================================"

# Process each SV (one position per line)
while IFS= read -r position || [[ -n "$position" ]]; do

    # Remove Windows carriage returns
    position="${position//$'\r'/}"

    # Skip empty lines, comments and header
    [[ -z "$position" ]] && continue
    [[ "$position" == "position" ]] && continue
    [[ "$position" == \#* ]] && continue

    # Parse chromosome, start and end
    IFS='_' read -r chr start end extra <<< "$position"

    # Validate position format
    if [[ -z "$chr" || ! "$start" =~ ^[0-9]+$ || ! "$end" =~ ^[0-9]+$ || -n "$extra" ]]; then
        echo "WARNING: Invalid SV position: $position"
        continue
    fi

    if (( 10#$start < 1 || 10#$end < 10#$start )); then
        echo "WARNING: Invalid coordinates: $position"
        continue
    fi

    POSITION_DIR="${BASE_DIR}/${position}"
    mkdir -p "$POSITION_DIR"

    SV_FASTA="${POSITION_DIR}/${position}.fasta"
    TEST_FASTA="${POSITION_DIR}/${position}_x${x}.fasta"
    OUTPUT_FILE="${POSITION_DIR}/${position}.lastz"

    echo
    echo "Processing: $position"
    echo "Tandem copies: $x"

    # Extract SV sequence from reference
    if ! samtools faidx "$reference" "${chr}:${start}-${end}" > "$SV_FASTA"; then
        echo "WARNING: Failed to extract sequence for $position"
        continue
    fi

    # Force uppercase FASTA header and sequence
    awk -v name="$position" '
        BEGIN {
            print ">" name
        }
        /^>/ {
            next
        }
        {
            printf "%s", toupper($0)
        }
        END {
            printf "\n"
        }
    ' "$SV_FASTA" > "${SV_FASTA}.tmp"

    mv "${SV_FASTA}.tmp" "$SV_FASTA"

    # Extract SV sequence
    seq=$(grep -v "^>" "$SV_FASTA" | tr -d '\r\n')

    # Skip empty sequences
    if [[ -z "$seq" ]]; then
        echo "WARNING: Empty sequence for $position"
        continue
    fi

    # Generate artificial tandem reference
    {
        echo ">${position}_x${x}"

        for ((i=0; i<x; i++)); do
            printf '%s' "$seq"
        done

        printf '\n'
    } > "$TEST_FASTA"

    echo "Generated: $TEST_FASTA"

    # Run LASTZ
    if ! lastz \
        "$TEST_FASTA" \
        "$SV_FASTA" \
        --strand=plus \
        --ambiguous=iupac \
        --format=general \
        --action:target=multiple \
        --action:query=unmask \
        --filter=identity:80 \
        --filter=coverage:50 \
        --output="$OUTPUT_FILE"; then

        echo "WARNING: LASTZ failed for $position"
        continue
    fi

    # Append alignment results
    if [[ -s "$OUTPUT_FILE" ]] && \
       (( $(wc -l < "$OUTPUT_FILE") > 1 )); then

        tail -n +2 "$OUTPUT_FILE" |
            awk -v sv="$position" '{
                print sv "\t" $0
            }' >> "$COMBINED_OUTPUT"

        echo "Alignment completed: $position"

    else
        echo "No hits for $position"
    fi

done < "$positions_file"

echo
echo "========================================"
echo "Finished."
echo "Combined output:"
echo "$COMBINED_OUTPUT"
echo "========================================"
