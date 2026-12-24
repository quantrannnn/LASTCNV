#!/usr/bin/env python3

import argparse
import pandas as pd


# ================================================================
# 1. READ AVAILABLE ALLELES
# ================================================================

def read_available_alleles(filename):

    allele_df = pd.read_csv(
        filename,
        sep="\t",
        dtype=str,
        usecols=[0, 1]
    )

    allele_df.columns = ["POS", "alleles"]

    available_alleles = {}

    for _, row in allele_df.iterrows():

        if pd.isna(row["POS"]) or pd.isna(row["alleles"]):
            continue

        position = str(row["POS"]).strip()

        alleles = []

        for value in str(row["alleles"]).split():

            try:
                alleles.append(int(value))
            except ValueError:
                continue

        if alleles:

            existing = available_alleles.get(position, [])

            available_alleles[position] = sorted(
                set(existing + alleles)
            )

    print(
        f"Loaded available allele information for "
        f"{len(available_alleles)} variants"
    )

    return available_alleles


# ================================================================
# 2. EXTRACT POSITION AND SAMPLE
# ================================================================

def extract_chr_start_end(id_str):

    parts = str(id_str).split("_")

    if len(parts) >= 3:
        return "_".join(parts[:3])

    return str(id_str)


def extract_sample(id_str):

    parts = str(id_str).split("_")

    if len(parts) >= 4:
        return parts[3]

    return str(id_str)


# ================================================================
# 3. CREATE READ-LEVEL ALLELE
# ================================================================

def create_allele(row):

    p_count = row["p_count"]
    p_cal = row["p_cal"]

    if pd.isna(p_count):
        return "NA"

    try:
        p_count = float(p_count)
    except (ValueError, TypeError):
        return "NA"

    p_cal_empty = (
        pd.isna(p_cal)
        or str(p_cal).strip() == ""
        or str(p_cal).strip().lower() == "empty"
    )

    # No allele information
    if p_count == 0 and p_cal_empty:
        return "NA"

    # p_count available, p_cal unavailable
    if p_count > 0 and p_cal_empty:
        return f"{int(p_count)}*"

    # Both values available
    if not p_cal_empty:

        try:
            p_cal_numeric = float(p_cal)

            # Perfect allele
            if (
                p_count >= 0
                and p_cal_numeric >= 0
                and p_count == p_cal_numeric
            ):
                return str(int(p_count))

            # Imperfect allele
            if p_count > 0 and p_cal_numeric >= 0:
                return f"{int(p_count)}_{int(p_cal_numeric)}"

        except (ValueError, TypeError):
            return "NA"

    return "NA"


# ================================================================
# 4. FILTER READ-LEVEL ALLELES
# ================================================================

def process_filter_allele(group_df, available_alleles):

    group_df = group_df.copy()

    position = group_df["chr_start_end"].iloc[0]

    allele_values = group_df["allele"].tolist()

    observed_perfect_alleles = []
    underscore_alleles = []

    for allele in allele_values:

        allele_str = str(allele)

        if allele_str.isdigit():
            observed_perfect_alleles.append(int(allele_str))

        elif "_" in allele_str:
            underscore_alleles.append(allele_str)

    observed_perfect_alleles = sorted(
        set(observed_perfect_alleles)
    )

    # Reference allele set
    if position in available_alleles:
        reference_alleles = available_alleles[position]
    else:
        reference_alleles = observed_perfect_alleles

    unique_underscore_count = len(
        set(underscore_alleles)
    )

    filter_allele_list = []

    for allele in allele_values:

        allele_str = str(allele)

        # Missing allele
        if allele_str == "NA":
            filter_allele_list.append("NA")

        # Perfect numeric allele
        elif allele_str.isdigit():
            filter_allele_list.append(allele_str)

        # Imperfect number_number allele
        elif "_" in allele_str:

            if unique_underscore_count == 1:
                filter_allele_list.append("NA")
            else:
                filter_allele_list.append(allele_str)

        # Imperfect number* allele
        elif allele_str.endswith("*"):

            try:
                star_number = int(allele_str[:-1])

                if not reference_alleles:
                    filter_allele_list.append(allele_str)

                elif star_number > max(reference_alleles):
                    filter_allele_list.append(allele_str)

                else:

                    closest = next(
                        (
                            ref
                            for ref in reference_alleles
                            if ref >= star_number
                        ),
                        None
                    )

                    if closest is not None:
                        filter_allele_list.append(
                            f"{closest}*"
                        )
                    else:
                        filter_allele_list.append(allele_str)

            except (ValueError, TypeError):
                filter_allele_list.append("NA")

        else:
            filter_allele_list.append("NA")

    group_df["filter_allele"] = filter_allele_list

    return group_df


# ================================================================
# 5. PROCESS P_COUNT TABLE
# ================================================================

def process_p_count_table(filename, available_alleles):

    df = pd.read_csv(
        filename,
        sep="\t",
        dtype={"ID": str}
    )

    required_columns = [
        "ID",
        "p_count",
        "p_cal"
    ]

    missing_columns = [
        col
        for col in required_columns
        if col not in df.columns
    ]

    if missing_columns:
        raise ValueError(
            f"Missing columns: {missing_columns}"
        )

    print(f"Original data shape: {df.shape}")

    df["p_count"] = pd.to_numeric(
        df["p_count"],
        errors="coerce"
    )

    df["chr_start_end"] = df["ID"].apply(
        extract_chr_start_end
    )

    df["sample"] = df["ID"].apply(
        extract_sample
    )

    df["allele"] = df.apply(
        create_allele,
        axis=1
    )

    result_dfs = []

    for position, group in df.groupby(
        "chr_start_end",
        sort=False
    ):

        processed_group = process_filter_allele(
            group,
            available_alleles
        )

        result_dfs.append(processed_group)

    if result_dfs:

        final_df = pd.concat(
            result_dfs
        ).sort_index().reset_index(drop=True)

    else:

        final_df = df.copy()

        final_df["filter_allele"] = pd.Series(
            dtype=str
        )

    print(
        f"Total processed read rows: {len(final_df):,}"
    )

    return final_df


# ================================================================
# 6. ALLELE SORTING
# ================================================================

def get_allele_sort_key(allele_str):

    allele_str = str(allele_str)

    try:

        if "_" in allele_str:

            first, second = allele_str.split("_", 1)

            return int(first), int(second)

        return int(allele_str), -1

    except (ValueError, TypeError):

        return float("inf"), float("inf")


# ================================================================
# 7. DETERMINE GENOTYPE AND QUALITY
# ================================================================

def determine_genotype_and_quality(allele_counts):

    numeric_alleles = sorted(
        [
            allele
            for allele in allele_counts
            if str(allele).isdigit()
        ],
        key=get_allele_sort_key
    )

    perfect_alleles = [
        allele
        for allele in numeric_alleles
        if allele_counts[allele]["perfect"] >= 1
    ]

    # ------------------------------------------------------------
    # Three or more perfect alleles
    # ------------------------------------------------------------

    if len(perfect_alleles) >= 3:
        return "./.", "CONFLICT"

    # ------------------------------------------------------------
    # Two perfect alleles
    # ------------------------------------------------------------

    if len(perfect_alleles) == 2:

        return (
            f"{perfect_alleles[0]}/{perfect_alleles[1]}",
            "HIGH"
        )

    # ------------------------------------------------------------
    # One perfect allele
    # ------------------------------------------------------------

    if len(perfect_alleles) == 1:

        perfect = perfect_alleles[0]

        perfect_value = int(perfect)

        higher_imperfect = [
            allele
            for allele in numeric_alleles
            if (
                allele != perfect
                and allele_counts[allele]["perfect"] == 0
                and allele_counts[allele]["imperfect"] >= 1
                and int(allele) > perfect_value
            )
        ]

        if higher_imperfect:

            second = max(
                higher_imperfect,
                key=get_allele_sort_key
            )

            return (
                f"{perfect}/{second}",
                "LOW"
            )

        return (
            f"{perfect}/{perfect}",
            "HIGH"
        )

    # ------------------------------------------------------------
    # No perfect numeric allele
    # ------------------------------------------------------------

    if numeric_alleles:

        max_allele = max(
            numeric_alleles,
            key=get_allele_sort_key
        )

        return (
            f"{max_allele}/{max_allele}",
            "LOW"
        )

    # ------------------------------------------------------------
    # Only underscore alleles
    # ------------------------------------------------------------

    if allele_counts:

        max_allele = max(
            allele_counts.keys(),
            key=get_allele_sort_key
        )

        return (
            f"{max_allele}/{max_allele}",
            "LOW"
        )

    return "./.", "MISSING"


# ================================================================
# 8. CREATE FULL GENOTYPE TABLE
# ================================================================

def create_full_genotype_table(df):

    genotype_data = []

    for (position, sample), group in df.groupby(
        ["chr_start_end", "sample"],
        sort=False
    ):

        filter_alleles = [
            str(allele)
            for allele in group["filter_allele"]
            if (
                pd.notna(allele)
                and str(allele) != "NA"
                and str(allele).strip() != ""
            )
        ]

        if not filter_alleles:
            continue

        # All read-level alleles
        allele_all = ",".join(filter_alleles)

        # Count perfect and imperfect evidence
        allele_counts = {}

        for allele_str in filter_alleles:

            if allele_str.endswith("*"):

                base_allele = allele_str[:-1]
                evidence_type = "imperfect"

            elif "_" in allele_str:

                base_allele = allele_str
                evidence_type = "imperfect"

            elif allele_str.isdigit():

                base_allele = allele_str
                evidence_type = "perfect"

            else:
                continue

            if base_allele not in allele_counts:

                allele_counts[base_allele] = {
                    "perfect": 0,
                    "imperfect": 0
                }

            allele_counts[
                base_allele
            ][evidence_type] += 1

        # --------------------------------------------------------
        # allele_count format:
        # allele (total:imperfect:perfect)
        # --------------------------------------------------------

        allele_count_parts = []

        for allele, counts in sorted(
            allele_counts.items(),
            key=lambda x: get_allele_sort_key(x[0])
        ):

            perfect = counts["perfect"]
            imperfect = counts["imperfect"]

            total = perfect + imperfect

            allele_count_parts.append(
                f"{allele} ({total}:{imperfect}:{perfect})"
            )

        allele_count = ", ".join(
            allele_count_parts
        )

        genotype, flag = determine_genotype_and_quality(
            allele_counts
        )

        genotype_data.append({
            "position": position,
            "sample": sample,
            "allele_all": allele_all,
            "allele_count": allele_count,
            "genotype": genotype,
            "flag": flag
        })

    return pd.DataFrame(
        genotype_data,
        columns=[
            "position",
            "sample",
            "allele_all",
            "allele_count",
            "genotype",
            "flag"
        ]
    )


# ================================================================
# 9. FILL MISSING GENOTYPES
# ================================================================

def fill_missing_genotypes(genotype_df, processed_df):

    all_samples = sorted(
        processed_df["sample"].dropna().unique()
    )

    all_positions = sorted(
        processed_df["chr_start_end"].dropna().unique()
    )

    print(
        f"Total variants: {len(all_positions):,}"
    )

    print(
        f"Total samples: {len(all_samples):,}"
    )

    complete = pd.MultiIndex.from_product(
        [
            all_positions,
            all_samples
        ],
        names=[
            "position",
            "sample"
        ]
    ).to_frame(index=False)

    final_df = complete.merge(
        genotype_df,
        on=[
            "position",
            "sample"
        ],
        how="left"
    )

    final_df["genotype"] = (
        final_df["genotype"]
        .fillna("./.")
    )

    final_df["flag"] = (
        final_df["flag"]
        .fillna("MISSING")
    )

    final_df["allele_all"] = (
        final_df["allele_all"]
        .fillna("")
    )

    final_df["allele_count"] = (
        final_df["allele_count"]
        .fillna("")
    )

    return final_df


# ================================================================
# 10. GENOTYPE QC
# ================================================================

def is_homozygous(genotype):

    genotype = str(genotype).strip()

    if genotype in [
        "",
        ".",
        "./.",
        ".|.",
        "NA",
        "MISSING"
    ]:
        return False

    if "/" in genotype:

        alleles = genotype.split("/")

    elif "|" in genotype:

        alleles = genotype.split("|")

    else:
        return False

    return (
        len(alleles) == 2
        and alleles[0] == alleles[1]
    )


def count_reads(allele_all):

    allele_all = str(allele_all).strip()

    if allele_all in [
        "",
        ".",
        "NA"
    ]:
        return 0

    return len([
        x
        for x in allele_all.split(",")
        if x.strip() != ""
    ])


def apply_genotype_qc(df, min_reads):

    df = df.copy()

    print(
        f"\nOriginal genotype rows: {len(df):,}"
    )

    # ------------------------------------------------------------
    # Remove rows containing position_sample_name1
    # ------------------------------------------------------------

    mask_remove = df.astype(str).apply(
        lambda col: col.str.contains(
            "position_sample_name1",
            regex=False
        )
    ).any(axis=1)

    df = df.loc[
        ~mask_remove
    ].copy()

    print(
        f"Rows after removing position_sample_name1: "
        f"{len(df):,}"
    )

    # ------------------------------------------------------------
    # Count reads and identify homozygous genotypes
    # ------------------------------------------------------------

    df["read_count"] = df["allele_all"].apply(
        count_reads
    )

    df["homozygous"] = df["genotype"].apply(
        is_homozygous
    )

    # ------------------------------------------------------------
    # Change HIGH to LOW when:
    #
    # 1. flag == HIGH
    # 2. genotype is homozygous
    # 3. read_count < min_reads
    # ------------------------------------------------------------

    change_to_low = (
        (df["flag"] == "HIGH")
        & df["homozygous"]
        & (df["read_count"] < min_reads)
    )

    print(
        f"HIGH changed to LOW "
        f"(minimum reads = {min_reads}): "
        f"{change_to_low.sum():,}"
    )

    df.loc[
        change_to_low,
        "flag"
    ] = "LOW"

    # Remove temporary columns
    df = df.drop(
        columns=[
            "read_count",
            "homozygous"
        ]
    )

    return df


# ================================================================
# 11. FLAG SUMMARY
# ================================================================

def make_summary(data, group_col):

    categories = [
        "MISSING",
        "HIGH",
        "LOW",
        "CONFLICT"
    ]

    counts = (
        data.groupby(
            [group_col, "flag"]
        )
        .size()
        .unstack(fill_value=0)
    )

    # Ensure all flag categories exist
    for category in categories:

        if category not in counts.columns:
            counts[category] = 0

    counts = counts[categories]

    total = counts.sum(axis=1)

    non_missing = (
        counts["HIGH"]
        + counts["LOW"]
        + counts["CONFLICT"]
    )

    result = pd.DataFrame(
        index=counts.index
    )

    result["TOTAL"] = total

    result["NON_MISSING"] = non_missing

    # Missing percentage: denominator = all observations
    result["MISSING_N"] = counts["MISSING"]

    result["MISSING_PERCENT"] = (
        counts["MISSING"]
        .div(total.where(total != 0))
        .mul(100)
        .fillna(0)
        .round(2)
    )

    # Other percentages: denominator = non-missing
    for category in [
        "HIGH",
        "LOW",
        "CONFLICT"
    ]:

        result[f"{category}_N"] = counts[category]

        result[f"{category}_PERCENT"] = (
            counts[category]
            .div(
                non_missing.where(
                    non_missing != 0
                )
            )
            .mul(100)
            .fillna(0)
            .round(2)
        )

    return result.reset_index()


# ================================================================
# MAIN
# ================================================================

def main():

    parser = argparse.ArgumentParser(
        description="LASTCNV genotype calling and QC",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )

    parser.add_argument(
        "-a",
        "--alleles",
        required=True,
        help="Available allele file (alleles_list.txt)"
    )

    parser.add_argument(
        "-n",
        "--min-reads",
        type=int,
        default=4,
        help=(
            "Minimum number of reads required "
            "to retain HIGH for homozygous genotypes"
        )
    )

    args = parser.parse_args()

    if args.min_reads < 0:
        parser.error("-n must be a non-negative integer")

    # ============================================================
    # 1. READ PROCESSING
    # ============================================================

    print("\n========== READ PROCESSING ==========")

    available_alleles = read_available_alleles(
        args.alleles
    )

    result_df = process_p_count_table(
        "p_count_table.txt",
        available_alleles
    )

    # ============================================================
    # 2. GENOTYPE CALLING
    # ============================================================

    print("\n========== GENOTYPE CALLING ==========")

    genotype_df = create_full_genotype_table(
        result_df
    )

    genotype_df = fill_missing_genotypes(
        genotype_df,
        result_df
    )

    genotype_df = genotype_df.sort_values(
        by=["position", "sample"]
    ).reset_index(drop=True)

    # ============================================================
    # 3. GENOTYPE QC
    # ============================================================

    print("\n========== GENOTYPE QC ==========")

    qc_df = apply_genotype_qc(
        genotype_df,
        args.min_reads
    )

    # Save ONLY final genotype table
    qc_df.to_csv(
        "genotype.txt",
        sep="\t",
        index=False
    )

    print("Saved: genotype.txt")

    # ============================================================
    # 4. SUMMARY PER ANIMAL
    # ============================================================

    animal_summary = make_summary(
        qc_df,
        group_col="sample"
    )

    animal_summary.to_csv(
        "flag_summary_per_animal.txt",
        sep="\t",
        index=False
    )

    print("Saved: flag_summary_per_animal.txt")

    # ============================================================
    # 5. SUMMARY PER SV
    # ============================================================

    sv_summary = make_summary(
        qc_df,
        group_col="position"
    )

    sv_summary.to_csv(
        "flag_summary_per_SV.txt",
        sep="\t",
        index=False
    )

    print("Saved: flag_summary_per_SV.txt")

    # ============================================================
    # FINAL SUMMARY
    # ============================================================

    print("\n========== FINAL SUMMARY ==========")

    print(f"Total read rows: {len(result_df):,}")
    print(f"Total genotype rows: {len(genotype_df):,}")
    print(f"Total final genotype rows: {len(qc_df):,}")

    print("\nFinal flag distribution:")
    print(qc_df["flag"].value_counts())

    print("\nOutput files:")
    print("  genotype.txt")
    print("  flag_summary_per_animal.txt")
    print("  flag_summary_per_SV.txt")


if __name__ == "__main__":
    main()