#!/usr/bin/env bash

set -euo pipefail

# ============================================================
# SV sequence extraction and LASTZ alignment
#
# Requirements:
#   - samtools
#   - lastz
#   - awk
#
# Usage:
#   bash script.sh \
#       -b bam_list.txt \
#       -p sv_positions.txt \
#       -r reference.fasta
# ============================================================

usage() {
    cat <<EOF
Usage: $(basename "$0") -b <bam_list.txt> -p <sv_positions.txt> -r <reference.fasta>

Required arguments:
  -b    BAM list (tab-separated: BAM_path sample_name)
  -p    SV positions (tab-separated: old_position new_position num_copy)
  -r    Reference genome FASTA
  -h    Display this help message

Position format:
  chromosome_start_end

Example:
  $(basename "$0") -b bam_list.txt -p sv_positions.txt -r genome.fa
EOF
}

# -----------------------------
# Parse arguments
# -----------------------------

bam_list=""
positions_file=""
reference=""

while getopts ":b:p:r:h" opt; do
    case "$opt" in
        b) bam_list="$OPTARG" ;;
        p) positions_file="$OPTARG" ;;
        r) reference="$OPTARG" ;;
        h) usage; exit 0 ;;
        *) usage >&2; exit 1 ;;
    esac
done

if [[ -z "$bam_list" || -z "$positions_file" || -z "$reference" ]]; then
    usage >&2
    exit 1
fi

# -----------------------------
# Check input files
# -----------------------------

for file in "$bam_list" "$positions_file" "$reference"; do
    if [[ ! -f "$file" ]]; then
        echo "ERROR: File not found: $file" >&2
        exit 1
    fi
done

# -----------------------------
# Check dependencies
# -----------------------------

for tool in samtools lastz awk; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "ERROR: $tool is not installed or not in PATH." >&2
        exit 1
    fi
done

# -----------------------------
# Index reference if necessary
# -----------------------------

if [[ ! -f "${reference}.fai" ]]; then
    echo "Indexing reference genome..."
    samtools faidx "$reference"
fi

# -----------------------------
# Configuration
# -----------------------------

BASE_DIR=$(pwd)

FLANK_SIZE=1000
MIN_MAPQ=20

LASTZ_IDENTITY=80
LASTZ_COVERAGE=20

FLANK_IDENTITY=90
FLANK_COVERAGE=80

HEADER=$'sample\t#score\tname1\tstrand1\tsize1\tzstart1\tend1\tname2\tstrand2\tsize2\tzstart2\tend2\tidentity\tidPct\tcoverage\tcovPct'

# -----------------------------
# Extract FASTA sequence
# -----------------------------

extract_reference() {

    local region="$1"
    local output="$2"
    local name="$3"

    samtools faidx "$reference" "$region" |
        awk -v name="$name" '
            /^>/ {print ">" name; next}
            {print}
        ' > "$output"
}

# -----------------------------
# Run LASTZ and append results
# -----------------------------

run_lastz() {

    local target="$1"
    local query="$2"
    local output="$3"
    local combined="$4"
    local sample="$5"
    local identity="$6"
    local coverage="$7"

    if [[ ! -s "$target" || ! -s "$query" ]]; then
        echo "WARNING: Empty FASTA for $sample. Skipping alignment." >&2
        return 0
    fi

    lastz "$target" "$query" \
        --strand=both \
        --ambiguous=iupac \
        --format=general \
        --action:target=multiple \
        --action:query=unmask \
        --filter=identity:"$identity" \
        --filter=coverage:"$coverage" \
        --output="$output"

    if [[ ! -s "$output" ]]; then
        echo "No LASTZ results: $sample"
        return 0
    fi

    # Skip LASTZ header and append sample name
    awk -v sample="$sample" '
        NR > 1 && NF > 0 {
            print sample "\t" $0
        }
    ' "$output" >> "$combined"
}

# ============================================================
# Process SV positions
# ============================================================

while IFS=$'\t' read -r old_position new_position num_copy || \
      [[ -n "${old_position:-}" ]]; do

    # Skip empty lines and comments
    [[ -z "$old_position" || "$old_position" == \#* ]] && continue

    echo "=================================================="
    echo "Processing SV: $new_position"
    echo "=================================================="

    # -----------------------------
    # Parse positions
    # -----------------------------

    IFS='_' read -r chr start end <<< "$new_position"
    IFS='_' read -r old_chr old_start old_end <<< "$old_position"

    # Validate coordinates
    if [[ ! "$start" =~ ^[0-9]+$ ||
          ! "$end" =~ ^[0-9]+$ ||
          ! "$old_start" =~ ^[0-9]+$ ||
          ! "$old_end" =~ ^[0-9]+$ ]]; then

        echo "WARNING: Invalid coordinates: $new_position" >&2
        continue
    fi

    if (( start < 1 || end < start ||
          old_start < 1 || old_end < old_start )); then
        echo "WARNING: Invalid coordinate range: $new_position" >&2
        continue
    fi

    # -----------------------------
    # Calculate flanking regions
    # -----------------------------

    upstream_start=$((old_start - FLANK_SIZE))
    upstream_end=$((old_start - 1))

    downstream_start=$((old_end + 1))
    downstream_end=$((old_end + FLANK_SIZE))

    # Prevent negative coordinates
    if (( upstream_start < 1 )); then
        upstream_start=1
    fi

    # -----------------------------
    # Create output directories
    # -----------------------------

    POSITION_DIR="$BASE_DIR/$new_position"

    TARGET_DIR="$POSITION_DIR/read_sequence"
    REF_DIR="$POSITION_DIR/reference_sequence"
    OUTPUT_DIR="$POSITION_DIR/lastz_result"

    mkdir -p "$TARGET_DIR" "$REF_DIR" "$OUTPUT_DIR"

    # -----------------------------
    # Extract reference sequences
    # -----------------------------

    UPSTREAM_FILE="$REF_DIR/${new_position}_upstream.fasta"
    DOWNSTREAM_FILE="$REF_DIR/${new_position}_downstream.fasta"
    QUERY_FILE="$REF_DIR/${new_position}.fasta"

    if (( upstream_end >= upstream_start )); then
        extract_reference \
            "$old_chr:$upstream_start-$upstream_end" \
            "$UPSTREAM_FILE" \
            "${new_position}_upstream"
    else
        : > "$UPSTREAM_FILE"
    fi

    extract_reference \
        "$old_chr:$downstream_start-$downstream_end" \
        "$DOWNSTREAM_FILE" \
        "${new_position}_downstream"

    extract_reference \
        "$chr:$start-$end" \
        "$QUERY_FILE" \
        "$new_position"

    # -----------------------------
    # Combined LASTZ output files
    # -----------------------------

    COMBINED_OUTPUT="$OUTPUT_DIR/${new_position}.txt"
    COMBINED_OUTPUT_UPSTREAM="$OUTPUT_DIR/${new_position}_upstream.txt"
    COMBINED_OUTPUT_DOWNSTREAM="$OUTPUT_DIR/${new_position}_downstream.txt"

    printf '%s\n' "$HEADER" > "$COMBINED_OUTPUT"
    printf '%s\n' "$HEADER" > "$COMBINED_OUTPUT_UPSTREAM"
    printf '%s\n' "$HEADER" > "$COMBINED_OUTPUT_DOWNSTREAM"

    # ========================================================
    # Process BAM files
    # ========================================================

    while IFS=$'\t' read -r bam_path sample_name || \
          [[ -n "${bam_path:-}" ]]; do

        [[ -z "$bam_path" || "$bam_path" == \#* ]] && continue

        if [[ -z "${sample_name:-}" ]]; then
            echo "WARNING: Missing sample name for $bam_path" >&2
            continue
        fi

        if [[ ! -f "$bam_path" ]]; then
            echo "WARNING: BAM file not found: $bam_path" >&2
            continue
        fi

        echo "Processing sample: $sample_name"

        FASTA_FILE="$TARGET_DIR/${sample_name}.fasta"

        # -----------------------------
        # Extract spanning reads
        # -----------------------------
        #
        # Use CIGAR-aware reference alignment coordinates.
        # Retain reads spanning the entire SV interval.
        #
        # Exclude unmapped, secondary and supplementary
        # alignments (SAM flags 0x4, 0x100 and 0x800).
        # -----------------------------

        samtools view \
            -q "$MIN_MAPQ" \
            -F 2308 \
            "$bam_path" \
            "$chr:$start-$end" |
        awk -v start="$start" -v end="$end" '
            function reference_length(cigar,    n, token, op, len, total) {
                total = 0

                while (match(cigar, /[0-9]+[MIDNSHP=X]/)) {
                    token = substr(cigar, RSTART, RLENGTH)
                    op = substr(token, length(token), 1)
                    len = substr(token, 1, length(token)-1)

                    if (op ~ /[MDN=X]/) {
                        total += len
                    }

                    cigar = substr(cigar, RSTART + RLENGTH)
                }

                return total
            }

            {
                alignment_start = $4
                alignment_end = alignment_start + reference_length($6) - 1

                if (alignment_start < start && alignment_end > end) {
                    print $1 "\t" $10
                }
            }
        ' |
        awk -F '\t' '
            NF == 2 && $2 != "*" {
                print ">" $1
                print $2
            }
        ' > "$FASTA_FILE"

        if [[ ! -s "$FASTA_FILE" ]]; then
            echo "WARNING: No spanning reads for $sample_name at $new_position"
            continue
        fi

        # -----------------------------
        # LASTZ: SV sequence
        # -----------------------------

        run_lastz \
            "$FASTA_FILE" \
            "$QUERY_FILE" \
            "$OUTPUT_DIR/${sample_name}.output" \
            "$COMBINED_OUTPUT" \
            "$sample_name" \
            "$LASTZ_IDENTITY" \
            "$LASTZ_COVERAGE"

        # -----------------------------
        # LASTZ: Upstream sequence
        # -----------------------------

        run_lastz \
            "$FASTA_FILE" \
            "$UPSTREAM_FILE" \
            "$OUTPUT_DIR/${sample_name}_upstream.output" \
            "$COMBINED_OUTPUT_UPSTREAM" \
            "$sample_name" \
            "$FLANK_IDENTITY" \
            "$FLANK_COVERAGE"

        # -----------------------------
        # LASTZ: Downstream sequence
        # -----------------------------

        run_lastz \
            "$FASTA_FILE" \
            "$DOWNSTREAM_FILE" \
            "$OUTPUT_DIR/${sample_name}_downstream.output" \
            "$COMBINED_OUTPUT_DOWNSTREAM" \
            "$sample_name" \
            "$FLANK_IDENTITY" \
            "$FLANK_COVERAGE"

    done < "$bam_list"

    echo "Completed SV: $new_position"

done < "$positions_file"

echo "=================================================="
echo "All SV positions processed successfully."
echo "=================================================="
