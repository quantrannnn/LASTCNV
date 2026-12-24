#!/usr/bin/env python3

import argparse
from collections import defaultdict

import pandas as pd


# ============================================================
# 1. BASIC FUNCTIONS
# ============================================================

def allele_sort_key(value):
    """Sort numeric and interval alleles."""
    try:
        parts = str(value).split("_")
        return (
            int(parts[0]),
            int(parts[1]) if len(parts) > 1 else -1
        )
    except (ValueError, IndexError):
        return (float("inf"), float("inf"))


def parse_id(id_str):
    """
    Expected:
        chromosome_start_end_sample_name1
    """
    if pd.isna(id_str):
        return None, None, None

    parts = str(id_str).split("_")

    if len(parts) < 5:
        return None, None, None

    return (
        "_".join(parts[:3]),
        parts[3],
        parts[4]
    )


def format_copy_number(value):
    if pd.isna(value):
        return "NA"

    value = float(value)

    return (
        str(int(value))
        if value.is_integer()
        else str(value)
    )


# ============================================================
# 2. CREATE ALLELES
# ============================================================

def make_allele(row):
    """
    Perfect:
        p_count == p_cal -> 2

    Imperfect:
        p_cal missing -> 2*
        p_count != p_cal -> 2_3
    """
    count = row["p_count"]
    cal = row["p_cal"]

    if pd.isna(count) or count < 0:
        return "NA"

    count = int(count)

    if pd.isna(cal):
        return f"{count}*" if count > 0 else "NA"

    if cal < 0:
        return "NA"

    cal = int(cal)

    if count == cal:
        return str(count)

    if count > 0:
        return f"{count}_{cal}"

    return "NA"


# ============================================================
# 3. NORMALIZE ALLELES WITHIN EACH SV
# ============================================================

def filter_group(group):
    """
    Normalize n* to an existing perfect allele
    when possible.

    Interval alleles are preserved for later selection.
    """
    group = group.copy()

    alleles = group["allele"].tolist()

    perfect = sorted({
        int(a)
        for a in alleles
        if isinstance(a, str) and a.isdigit()
    })

    def filter_one(allele):

        if allele == "NA":
            return "NA"

        if allele.isdigit():
            return allele

        if "_" in allele:
            return allele

        if allele.endswith("*"):

            try:
                number = int(allele[:-1])
            except ValueError:
                return "NA"

            if not perfect or number > perfect[-1]:
                return allele

            target = next(
                p for p in perfect
                if p >= number
            )

            return f"{target}*"

        return "NA"

    group["filter_allele"] = group["allele"].map(filter_one)

    return group


# ============================================================
# 4. PROCESS P_COUNT TABLE
# ============================================================

def process_p_count_table(filename):

    df = pd.read_csv(
        filename,
        sep="\t",
        dtype={"ID": str}
    )

    required = {
        "ID",
        "p_count",
        "p_cal",
        "overlap_length"
    }

    missing = required - set(df.columns)

    if missing:
        raise ValueError(
            f"Missing columns: {sorted(missing)}"
        )

    for col in (
        "p_count",
        "p_cal",
        "overlap_length"
    ):
        df[col] = pd.to_numeric(
            df[col],
            errors="coerce"
        )

    if df.empty:
        for col in (
            "POS",
            "sample",
            "name1",
            "allele",
            "filter_allele"
        ):
            df[col] = pd.Series(dtype="object")

        return df

    parsed = df["ID"].apply(parse_id)

    df[["POS", "sample", "name1"]] = pd.DataFrame(
        parsed.tolist(),
        index=df.index
    )

    df = df[df["POS"].notna()].copy()

    df["allele"] = df.apply(
        make_allele,
        axis=1
    )

    if df.empty:
        df["filter_allele"] = pd.Series(dtype="object")
        return df

    return pd.concat(
        [
            filter_group(group)
            for _, group in df.groupby(
                "POS",
                sort=False
            )
        ],
        ignore_index=True
    )


# ============================================================
# 5. ALLELE INTERVALS
# ============================================================

def allele_range(allele):

    allele = str(allele).rstrip("*")

    try:
        parts = [
            int(x)
            for x in allele.split("_")
        ]
    except ValueError:
        return None

    if not parts:
        return None

    return min(parts), max(parts)


def alleles_overlap(allele1, allele2):

    range1 = allele_range(allele1)
    range2 = allele_range(allele2)

    if range1 is None or range2 is None:
        return False

    return (
        range1[0] <= range2[1]
        and range2[0] <= range1[1]
    )


# ============================================================
# 6. COUNT ALLELE EVIDENCE
# ============================================================

def count_allele_evidence(group):
    """
    counts[allele] = [imperfect_count, perfect_count]

    Output:
        allele (total:imperfect:perfect)
    """
    counts = defaultdict(lambda: [0, 0])

    for allele in group["filter_allele"]:

        if pd.isna(allele) or allele == "NA":
            continue

        allele = str(allele)

        if allele.endswith("*"):

            base = allele[:-1]

            if base.isdigit():
                counts[base][0] += 1

        elif allele.isdigit():

            counts[allele][1] += 1

        elif "_" in allele:

            if allele_range(allele) is not None:
                counts[allele][0] += 1

    return counts


# ============================================================
# 7. SELECT ALLELES
# ============================================================

def select_alleles(counts):
    """
    Rules:

    1. Keep all numeric alleles with perfect_count > 0.

    2. Find the single largest imperfect-only allele
       across the entire SV.

    3. Keep it only if it does not overlap a selected
       perfect allele.

    4. If it overlaps, discard it without fallback.

    5. Never change evidence counts.
    """

    # Step 1: Retain all perfect alleles.
    selected = sorted(
        [
            allele
            for allele, values in counts.items()
            if allele.isdigit() and values[1] > 0
        ],
        key=allele_sort_key
    )

    # Step 2: Identify all imperfect-only candidates.
    imperfect_candidates = []

    for allele, values in counts.items():

        imperfect_count, perfect_count = values

        if perfect_count > 0:
            continue

        if imperfect_count == 0:
            continue

        interval = allele_range(allele)

        if interval is None:
            continue

        highest_value = interval[1]

        imperfect_candidates.append(
            (allele, highest_value)
        )

    # Step 3: Find largest BEFORE overlap filtering.
    if imperfect_candidates:

        imperfect_candidates.sort(
            key=lambda x: (
                -x[1],
                allele_sort_key(x[0])
            )
        )

        largest_allele = imperfect_candidates[0][0]

        # Step 4: Keep only if non-overlapping.
        if not any(
            alleles_overlap(largest_allele, existing)
            for existing in selected
        ):
            selected.append(largest_allele)

    return sorted(
        selected,
        key=allele_sort_key
    )


# ============================================================
# 8. CREATE ALLELES_LIST.TXT
# ============================================================

def create_population_table(df):

    columns = [
        "POS",
        "TYPE",
        "alleles",
        "number_of_alleles",
        "allele_count",
        "median_overlap_length"
    ]

    records = []

    for pos, group in df.groupby(
        "POS",
        sort=False
    ):

        counts = count_allele_evidence(group)

        alleles = select_alleles(counts)

        median = group["overlap_length"].median()

        sv_type = (
            "NA"
            if pd.isna(median)
            else "IR"
            if median > 50
            else "TR"
        )

        allele_count = ", ".join(
            f"{allele} "
            f"({counts[allele][0] + counts[allele][1]}:"
            f"{counts[allele][0]}:"
            f"{counts[allele][1]})"
            for allele in alleles
        )

        records.append({
            "POS": pos,
            "TYPE": sv_type,
            "alleles": " ".join(alleles),
            "number_of_alleles": len(alleles),
            "allele_count": allele_count,
            "median_overlap_length": median
        })

    return pd.DataFrame(
        records,
        columns=columns
    )


# ============================================================
# 9. SELECT REPRESENTATIVE READ
# ============================================================

def select_representative_read(
    group,
    allele,
    median_overlap,
    available_names=None
):
    """
    Numeric allele:
        Prefer perfect evidence (e.g. 2).
        Otherwise use imperfect evidence (e.g. 2*).

    Interval allele:
        Use imperfect evidence (e.g. 5_6).

    Choose overlap_length closest to SV median.
    """
    allele = str(allele)

    candidates = group[
        group["name1"].notna()
    ].copy()

    if available_names is not None:
        candidates = candidates[
            candidates["name1"].isin(available_names)
        ].copy()

    if candidates.empty:
        return None

    if allele.isdigit():

        perfect_rows = candidates[
            candidates["filter_allele"] == allele
        ]

        imperfect_rows = candidates[
            candidates["filter_allele"] == allele + "*"
        ]

        if not perfect_rows.empty:
            candidates = perfect_rows.copy()

        elif not imperfect_rows.empty:
            candidates = imperfect_rows.copy()

        else:
            return None

    else:

        candidates = candidates[
            candidates["filter_allele"] == allele
        ].copy()

        if candidates.empty:
            return None

    if pd.notna(median_overlap):

        candidates["_distance"] = (
            candidates["overlap_length"]
            - median_overlap
        ).abs()

        candidates["_distance"] = (
            candidates["_distance"].fillna(float("inf"))
        )

        candidates = candidates.sort_values(
            "_distance",
            kind="stable"
        )

    return candidates.iloc[0]


# ============================================================
# 10. GENERATE QC_READ.TXT
# ============================================================

def create_qc_read_table(
    processed_df,
    population_df,
    lastz_filename,
    output_filename="QC_read.txt"
):

    lastz_df = pd.read_csv(
        lastz_filename,
        sep="\t",
        dtype={
            "position": str,
            "name1": str,
            "name2": str
        }
    )

    required = {
        "position",
        "name1",
        "name2",
        "qual"
    }

    missing = required - set(lastz_df.columns)

    if missing:
        raise ValueError(
            f"Missing LASTZ columns: {sorted(missing)}"
        )

    lastz_groups = {
        key: group
        for key, group in lastz_df.groupby(
            ["position", "name1"],
            sort=False
        )
    }

    read_groups = {
        pos: group
        for pos, group in processed_df.groupby(
            "POS",
            sort=False
        )
    }

    available_by_position = defaultdict(set)

    for position, name1 in lastz_groups:
        available_by_position[position].add(name1)

    qc_output = []

    selected_read_count = 0
    missing_read_count = 0
    missing_alignment_count = 0

    for _, sv_row in population_df.iterrows():

        position = sv_row["POS"]

        allele_string = sv_row["alleles"]

        if pd.isna(allele_string):
            continue

        alleles = str(allele_string).split()

        if not alleles:
            continue

        median_overlap = sv_row[
            "median_overlap_length"
        ]

        position_group = read_groups.get(position)

        if position_group is None:
            missing_read_count += len(alleles)
            continue

        available_names = available_by_position.get(
            position,
            set()
        )

        for allele in alleles:

            if allele.isdigit():

                evidence_rows = position_group[
                    position_group["filter_allele"].isin(
                        [allele, allele + "*"]
                    )
                ]

            else:

                evidence_rows = position_group[
                    position_group["filter_allele"] == allele
                ]

            if evidence_rows.empty:
                missing_read_count += 1
                continue

            selected_read = select_representative_read(
                group=position_group,
                allele=allele,
                median_overlap=median_overlap,
                available_names=available_names
            )

            if selected_read is None:
                missing_alignment_count += 1
                continue

            name1 = str(selected_read["name1"])

            lastz_rows = lastz_groups.get(
                (position, name1)
            )

            if lastz_rows is None:
                missing_alignment_count += 1
                continue

            selected_read_count += 1

            p_count = format_copy_number(
                selected_read["p_count"]
            )

            p_cal = format_copy_number(
                selected_read["p_cal"]
            )

            number_of_copy = f"{p_count}:{p_cal}"

            for _, lastz_row in lastz_rows.iterrows():

                new_row = lastz_row.copy()

                qual_value = str(
                    lastz_row["qual"]
                ).strip().upper()

                name2 = str(lastz_row["name2"])

                if qual_value == "U":
                    new_row["name2"] = (
                        name2 + "_upstream"
                    )

                elif qual_value == "D":
                    new_row["name2"] = (
                        name2 + "_downstream"
                    )

                new_row = new_row.drop(
                    labels="qual",
                    errors="ignore"
                )

                new_row["number_of_copy"] = number_of_copy

                qc_output.append(new_row)

    output_columns = [
        col
        for col in lastz_df.columns
        if col != "qual"
    ] + ["number_of_copy"]

    qc_df = pd.DataFrame(
        qc_output,
        columns=output_columns
    )

    qc_df.to_csv(
        output_filename,
        sep="\t",
        index=False,
        na_rep="NA"
    )

    print(f"Saved {output_filename}")
    print(f"  Selected reads: {selected_read_count}")
    print(f"  Alignment rows: {len(qc_df)}")
    print(f"  Alleles without matching reads: {missing_read_count}")
    print(
        "  Alleles without LASTZ alignments: "
        f"{missing_alignment_count}"
    )

    return qc_df


# ============================================================
# 11. MAIN
# ============================================================

def main():

    parser = argparse.ArgumentParser(
        description=(
            "Summarize population alleles and generate "
            "representative LASTZ QC alignments"
        )
    )

    parser.add_argument(
        "input",
        nargs="?",
        default="p_count_table.txt",
        help="Input p_count table"
    )

    parser.add_argument(
        "lastz",
        nargs="?",
        default="lastz_output.txt",
        help="LASTZ alignment output"
    )

    args = parser.parse_args()

    processed = process_p_count_table(
        args.input
    )

    population = create_population_table(
        processed
    )

    population.to_csv(
        "alleles_list.txt",
        sep="\t",
        index=False,
        na_rep="NA"
    )

    print(
        f"Saved alleles_list.txt "
        f"({len(population)} SVs)"
    )

    create_qc_read_table(
        processed_df=processed,
        population_df=population,
        lastz_filename=args.lastz,
        output_filename="QC_read.txt"
    )

    print("\nPopulation allele summary:")
    print(
        population.head().to_string(index=False)
    )


if __name__ == "__main__":
    main()
