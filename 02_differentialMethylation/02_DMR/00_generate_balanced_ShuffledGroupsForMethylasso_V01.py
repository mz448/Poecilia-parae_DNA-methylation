
#!/usr/bin/env python3
# DATE: 20261118
# AUTHOR: MZF
# SCRIPT: generate_balanced_ShuffledGroupsForMethylasso_V01.py
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# GOAL:
#   Generate 9 complete balanced shuffled datasets from 9 biological males.
#
#   Each dataset contains:
#     - 3 pseudo-morph groups (one Immaculata, one Parae, one Yellow)
#     - 3 shuffled-sex contrasts (Females vs each pseudo-morph)
#     - 3 shuffled-morph contrasts (all pairwise pseudo-morph comparisons)
#
# RULES:
#   1. Every pseudo-morph contains exactly one male of each morph.
#   2. Every male appears exactly once within each shuffled dataset.
#   3. All 27 possible pseudo-morph compositions are used exactly once.
#   4. No individual occurs on both sides of a shuffled-morph contrast.
#   5. The 9 datasets and 27 pseudo-morph IDs are deterministic.
#
# OUTPUT:
#   balanced_pseudomorphs.csv       (27 rows)
#   balanced_shuffled_contrasts.csv (54 rows)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

import csv
from itertools import product, combinations
from pathlib import Path

# 1. Define biological samples ####

immac = ["i10", "i11", "i12"]
parae = ["p04", "p05", "p06"]
yellow = ["y07", "y08", "y09"]

females = ["f001", "f002", "f003"]

output_dir = Path("shuffled_datasets")
output_dir.mkdir(parents=True, exist_ok=True)


# 2. Generate all 27 possible pseudo-morph groups ####

all_possible_groups = set(product(immac, parae, yellow))

assert len(all_possible_groups) == 27


# 3. Generate 9 complete balanced shuffled datasets ####
#
# Use cyclic permutations to ensure:
#   - All 9 males are represented in each dataset.
#   - No pseudo-morph composition is repeated between datasets.
#
# The starting arrangements reproduce Dataset 01 from the original analysis.
#
# Dataset 01:
#   sM_01 = i10 + p05 + y09
#   sM_02 = i11 + p06 + y07
#   sM_03 = i12 + p04 + y08

parae_base = ["p05", "p06", "p04"]
yellow_base = ["y09", "y07", "y08"]


def rotate(values, n):
    """Rotate a list to the left by n positions."""
    return values[n:] + values[:n]


pseudomorphs = []
dataset_number = 0
group_number = 0

for parae_shift in range(3):

    # Three different Yellow arrangements for each Parae arrangement
    for yellow_offset in range(3):

        dataset_number += 1
        dataset_id = f"{dataset_number:02d}"

        p_order = rotate(parae_base, parae_shift)
        y_order = rotate(
            yellow_base,
            (parae_shift + yellow_offset) % 3
        )

        # Build three non-overlapping pseudo-morph groups
        for index in range(3):

            group_number += 1

            pseudomorphs.append({
                "Shuffled_dataset": dataset_id,
                "Pseudomorph_number": f"{index + 1:02d}",
                "Unique_ID": f"sM_{group_number:02d}",
                "Immaculata": immac[index],
                "Parae": p_order[index],
                "Yellow": y_order[index]
            })


# 4. Validate pseudo-morph compositions ####

observed_groups = {
    (g["Immaculata"], g["Parae"], g["Yellow"])
    for g in pseudomorphs
}

# All 27 theoretical compositions must occur exactly once
assert len(pseudomorphs) == 27
assert observed_groups == all_possible_groups

# Check each dataset independently
for dataset_id in sorted({
    g["Shuffled_dataset"] for g in pseudomorphs
}):

    groups = [
        g for g in pseudomorphs
        if g["Shuffled_dataset"] == dataset_id
    ]

    assert len(groups) == 3

    # Every biological male must occur exactly once
    assert sorted(g["Immaculata"] for g in groups) == sorted(immac)
    assert sorted(g["Parae"] for g in groups) == sorted(parae)
    assert sorted(g["Yellow"] for g in groups) == sorted(yellow)


# 5. Generate shuffled-sex and shuffled-morph contrasts ####

def sample_list(group):
    """Extract the three sample IDs from a pseudo-morph."""
    return [
        group["Immaculata"],
        group["Parae"],
        group["Yellow"]
    ]


contrasts = []

for dataset_id in sorted({
    g["Shuffled_dataset"] for g in pseudomorphs
}):

    groups = [
        g for g in pseudomorphs
        if g["Shuffled_dataset"] == dataset_id
    ]

    # A. Three shuffled-sex contrasts
    #    The female group is constant.
    for group in groups:

        contrasts.append({
            "Shuffled_dataset": dataset_id,
            "Contrast_type": "shuffled_sex",
            "Contrast_ID": f"f_vs_{group['Unique_ID']}",
            "Group_1": "f",
            "Group_2": group["Unique_ID"],
            "Samples_1": ",".join(females),
            "Samples_2": ",".join(sample_list(group))
        })

    # B. Three shuffled-morph contrasts
    #    combinations() prevents reversed duplicates.
    for group1, group2 in combinations(groups, 2):

        samples1 = sample_list(group1)
        samples2 = sample_list(group2)

        # No individual may appear on both sides
        assert set(samples1).isdisjoint(set(samples2))

        contrasts.append({
            "Shuffled_dataset": dataset_id,
            "Contrast_type": "shuffled_morph",
            "Contrast_ID": (
                f"{group1['Unique_ID']}_vs_{group2['Unique_ID']}"
            ),
            "Group_1": group1["Unique_ID"],
            "Group_2": group2["Unique_ID"],
            "Samples_1": ",".join(samples1),
            "Samples_2": ",".join(samples2)
        })


# 6. Validate contrast counts and uniqueness ####

sex_contrasts = [
    c for c in contrasts
    if c["Contrast_type"] == "shuffled_sex"
]

morph_contrasts = [
    c for c in contrasts
    if c["Contrast_type"] == "shuffled_morph"
]

assert len(sex_contrasts) == 27
assert len(morph_contrasts) == 27
assert len(contrasts) == 54

assert len({c["Contrast_ID"] for c in contrasts}) == 54


# 7. Export results ####

def write_csv(filename, rows):
    """Write a list of dictionaries to a CSV file."""
    with open(output_dir / filename, "w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


write_csv("balanced_pseudomorphs.csv", pseudomorphs)
write_csv("balanced_shuffled_contrasts.csv", contrasts)


# Print validation summary ####

print("=== Balanced shuffled dataset generation completed ===")
print(f"Complete shuffled datasets: {dataset_number}")
print(f"Unique pseudo-morph groups: {len(observed_groups)}")
print(f"Shuffled-sex contrasts: {len(sex_contrasts)}")
print(f"Shuffled-morph contrasts: {len(morph_contrasts)}")
print(f"Total contrasts: {len(contrasts)}")
print("All validation checks passed.")
print(f"Output directory: {output_dir.resolve()}")





# 8. Generate MethyLasso-ready command strings ####
#
# GOAL:
#   Generate three-line Bash commands for all 54 shuffled contrasts.
#   These commands can be copied directly into the SLURM MethyLasso script.
#
# OUTPUT:
#   balanced_shuffled_contrasts_commands.csv
#
#   Contains all columns from balanced_shuffled_contrasts.csv,
#   plus three additional columns:
#     - Command_line_1
#     - Command_line_2
#     - Command_line_3
#
# RULES:
#   1. Preserve existing group IDs and contrast IDs.
#   2. Format all sample numbers with exactly three digits.
#   3. Use the correct phenotype prefix (f, i, p, y).
#   4. Preserve Bash syntax, including quotes and backslashes.
#   5. Use the appropriate output subdirectory for each contrast.
#   6. Keep the original contrast ordering.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

import re


def format_methylasso_sample(sample_id):
    """
    Convert a biological sample ID into a MethyLasso input filename.

    Examples:
        f001 -> methylasso.fmem001.txt
        i10  -> methylasso.imem010.txt
        p04  -> methylasso.pmem004.txt
        y09  -> methylasso.ymem009.txt
    """

    match = re.fullmatch(r"([fipy])(\d{1,3})", sample_id)

    if match is None:
        raise ValueError(f"Invalid sample ID: {sample_id}")

    phenotype, number = match.groups()

    return f"methylasso.{phenotype}mem{int(number):03d}.txt"


def format_methylasso_samples(samples):
    """
    Convert a comma-separated list of biological sample IDs
    into a comma-separated list of MethyLasso filenames.
    """

    sample_ids = [sample.strip() for sample in samples.split(",")]

    # Every contrast group must contain exactly three unique samples.
    assert len(sample_ids) == 3
    assert len(set(sample_ids)) == 3

    return ",".join(
        format_methylasso_sample(sample)
        for sample in sample_ids
    )


# Generate commands for all contrasts.
contrasts_with_commands = []

for contrast in contrasts:

    group1 = contrast["Group_1"]
    group2 = contrast["Group_2"]

    contrast_type = contrast["Contrast_type"]
    contrast_id = contrast["Contrast_ID"]

    # Format input filenames for both groups.
    files1 = format_methylasso_samples(contrast["Samples_1"])
    files2 = format_methylasso_samples(contrast["Samples_2"])

    # Confirm that the two sides do not share biological samples.
    samples1 = set(contrast["Samples_1"].split(","))
    samples2 = set(contrast["Samples_2"].split(","))

    assert samples1.isdisjoint(samples2)

    # Validate contrast type and group naming.
    assert contrast_type in {"shuffled_sex", "shuffled_morph"}

    if contrast_type == "shuffled_sex":
        assert group1 == "f"
        assert group2.startswith("sM_")

    if contrast_type == "shuffled_morph":
        assert group1.startswith("sM_")
        assert group2.startswith("sM_")
        assert group1 != group2

    # Construct the three lines of the Bash command.
    #
    # Each of the first two lines ends with a literal backslash
    # to preserve Bash multiline command syntax.

    command_line_1 = (
        f'run_methylasso {group1} "{files1}"' + " \\"
    )

    command_line_2 = (
        f'               {group2} "{files2}"' + " \\"
    )

    command_line_3 = (
        f'               $OUTBASE/{contrast_type}/{contrast_id}'
    )

    # Retain original metadata and append command columns.
    contrasts_with_commands.append({
        **contrast,
        "Command_line_1": command_line_1,
        "Command_line_2": command_line_2,
        "Command_line_3": command_line_3
    })


# 9. Validate and export MethyLasso commands ####

assert len(contrasts_with_commands) == 54

# Confirm all commands end correctly.
for row in contrasts_with_commands:

    assert row["Command_line_1"].endswith("\\")
    assert row["Command_line_2"].endswith("\\")
    assert row["Command_line_3"].startswith(
        "               $OUTBASE/"
    )

    # All sample filenames must contain a three-digit number.
    filenames = re.findall(
        r"methylasso\.[fipy]mem\d+\.txt",
        row["Command_line_1"] + row["Command_line_2"]
    )

    assert len(filenames) == 6

    for filename in filenames:
        assert re.fullmatch(
            r"methylasso\.[fipy]mem\d{3}\.txt",
            filename
        )


# Export CSV with the three additional command columns.
write_csv(
    "balanced_shuffled_contrasts_commands.csv",
    contrasts_with_commands
)


# 10. Print command-generation summary ####

print("=== MethyLasso command generation completed ===")
print(f"Commands generated: {len(contrasts_with_commands)}")
print(f"Shuffled-sex commands: {len(sex_contrasts)}")
print(f"Shuffled-morph commands: {len(morph_contrasts)}")
print("All command validation checks passed.")
print(
    "Output file:",
    output_dir / "balanced_shuffled_contrasts_commands.csv"
)


# Print the first command as an example.
print("\n=== Example MethyLasso command ===")

example = contrasts_with_commands[0]

print(example["Command_line_1"])
print(example["Command_line_2"])
print(example["Command_line_3"])
print("wait")



