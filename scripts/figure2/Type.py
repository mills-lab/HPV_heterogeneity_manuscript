import os
import csv
import glob
import pickle
import numpy as np


# paths
SEARCHHPV_DIR = (
    "/scratch/chadbren_root/chadbren99/ppxinyi/15361/orignial_fastq_searcHPV_result2makeup"
)

INTEGRATION_TYPE_DIR = (
    "/scratch/chadbren_root/chadbren99/ppxinyi/15361/integration_type"
)

CLUSTER_READ_DEPTH_DIR = os.path.join(
    INTEGRATION_TYPE_DIR,
    "clusterReadDepth"
)

SAMPLE_LIST_FILE = os.path.join(
    SEARCHHPV_DIR,
    "sample.txt"
)

READ_DEPTH_SUMMARY = os.path.join(
    SEARCHHPV_DIR,
    "readDepthAll.txt"
)

SP_GENERATION_SUMMARY = os.path.join(
    INTEGRATION_TYPE_DIR,
    "sp_ins_generation_summary2.csv"
)

OUTPUT_SAMPLE_FILE = os.path.join(
    INTEGRATION_TYPE_DIR,
    "duplication_structure_sample_classification2.csv"
)

OUTPUT_STRUCTURE_FILE = os.path.join(
    INTEGRATION_TYPE_DIR,
    "duplication_structure_details2.csv"
)


# readDepthAll.txt gene order: E2F2, CD52, MAP2K4, PPM1D
MAP2K4_INDEX = 2


# Type2 cutoffs, same as defineDup(1, 2, 1) in the notebook

# max gap between neighbouring sites in one cluster
CLUSTER_GAP_BP = 500000

# round(max split-read CN) > 1
BREAKPOINT_CN_CUTOFF = 1

# round(max depth CN) > 2
OVERALL_CN_CUTOFF = 2

# number of sites in cluster > 1
CLUSTER_SIZE_CUTOFF = 1


def normalize_sample_name(sample):
    sample = str(sample).strip()

    if sample.startswith("Sample_"):
        sample = sample[len("Sample_"):]

    return sample


def normalize_chromosome(chromosome):
    chromosome = str(chromosome).strip()

    if chromosome.startswith("chr"):
        chromosome = chromosome[len("chr"):]

    return chromosome


def read_sample_list(sample_file):
    samples = []

    with open(sample_file) as input_file:
        for row in input_file:
            sample = row.strip()

            if not sample:
                continue

            sample = normalize_sample_name(sample)
            samples.append(sample)

    # drop duplicates, keep order
    return list(dict.fromkeys(samples))


# MAP2K4 mean depth = total depth / covered bases
def load_map2k4_average_depth(
    read_depth_summary
):
    map2k4_average_depth = {}

    with open(read_depth_summary) as input_file:
        for line_number, row in enumerate(
            input_file,
            start=1
        ):
            row = row.strip()

            if not row:
                continue

            columns = row.split("\t")

            if len(columns) < 3:
                print(
                    f"[WARNING] Invalid readDepthAll row "
                    f"{line_number}: {row}"
                )
                continue

            sample = normalize_sample_name(
                columns[0]
            )

            depth_values = columns[1].split(",")
            length_values = columns[2].split(",")

            if (
                len(depth_values) <= MAP2K4_INDEX
                or len(length_values) <= MAP2K4_INDEX
            ):
                print(
                    f"[WARNING] Missing MAP2K4 values "
                    f"for {sample}"
                )
                continue

            try:
                total_depth = float(
                    depth_values[MAP2K4_INDEX]
                )

                covered_length = float(
                    length_values[MAP2K4_INDEX]
                )

            except ValueError:
                print(
                    f"[WARNING] Invalid MAP2K4 values "
                    f"for {sample}"
                )
                continue

            if covered_length <= 0:
                print(
                    f"[WARNING] MAP2K4 covered length "
                    f"is zero for {sample}"
                )
                continue

            average_depth = (
                total_depth / covered_length
            )

            map2k4_average_depth[
                sample
            ] = average_depth

            print(
                f"[INFO] {sample}: "
                f"MAP2K4 average depth = "
                f"{average_depth:.6f}"
            )

    return map2k4_average_depth


def find_genome_fusion_files(
    searchhpv_dir,
    sample
):
    call_fusion_directory = os.path.join(
        searchhpv_dir,
        f"{sample}_hpv16",
        "call_fusion"
    )

    if not os.path.isdir(
        call_fusion_directory
    ):
        print(
            f"[WARNING] Missing call_fusion directory: "
            f"{call_fusion_directory}"
        )
        return []

    pattern = os.path.join(
        call_fusion_directory,
        "*genome_fusion.sort.txt"
    )

    return sorted(glob.glob(pattern))


# write sp_ins.txt: normSp = 2 * split reads / MAP2K4 depth
def generate_sp_ins(
    sample,
    searchhpv_dir,
    output_parent_directory,
    map2k4_average_depth
):
    genome_fusion_files = (
        find_genome_fusion_files(
            searchhpv_dir,
            sample
        )
    )

    if not genome_fusion_files:
        print(
            f"[WARNING] No genome_fusion.sort.txt "
            f"found for {sample}"
        )
        return None, 0, 0

    sample_output_directory = os.path.join(
        output_parent_directory,
        sample
    )

    os.makedirs(
        sample_output_directory,
        exist_ok=True
    )

    output_file = os.path.join(
        sample_output_directory,
        "sp_ins.txt"
    )

    rows_written = 0
    invalid_rows = 0

    with open(output_file, "w") as output:
        output.write(
            "chro\tpos\tsp\tnormSp\n"
        )

        for genome_fusion_file in (
            genome_fusion_files
        ):
            print(
                f"[INFO] {sample}: reading "
                f"{genome_fusion_file}"
            )

            with open(
                genome_fusion_file
            ) as input_file:
                # skip header
                input_file.readline()

                for line_number, row in enumerate(
                    input_file,
                    start=2
                ):
                    row = row.strip()

                    if not row:
                        continue

                    fields = row.split("\t")

                    if len(fields) < 3:
                        invalid_rows += 1
                        continue

                    chromosome = (
                        normalize_chromosome(
                            fields[0]
                        )
                    )

                    try:
                        position = int(fields[1])
                        split_read_count = int(
                            fields[2]
                        )
                    except ValueError:
                        invalid_rows += 1
                        continue

                    normalized_sp = (
                        2
                        * split_read_count
                        / map2k4_average_depth
                    )

                    output.write(
                        f"{chromosome}\t"
                        f"{position}\t"
                        f"{split_read_count}\t"
                        f"{normalized_sp}\n"
                    )

                    rows_written += 1

    print(
        f"[INFO] {sample}: generated "
        f"{output_file}; "
        f"rows = {rows_written}"
    )

    return (
        output_file,
        rows_written,
        invalid_rows
    )


def read_split_read_cn(sp_file):
    split_read_cn = {}

    if sp_file is None:
        return None

    if not os.path.isfile(sp_file):
        print(
            f"[WARNING] Missing sp_ins.txt: "
            f"{sp_file}"
        )
        return None

    with open(sp_file) as input_file:
        input_file.readline()

        for row in input_file:
            row = row.strip()

            if not row:
                continue

            fields = row.split("\t")

            if len(fields) < 4:
                continue

            chromosome = normalize_chromosome(
                fields[0]
            )

            try:
                position = int(fields[1])
                normalized_sp = float(
                    fields[3]
                )
            except ValueError:
                continue

            key = (chromosome, position)

            split_read_cn.setdefault(
                key,
                []
            ).append(normalized_sp)

    # keep the max if a breakpoint shows up more than once
    return {
        key: max(values)
        for key, values
        in split_read_cn.items()
    }


# integration sites from filteredSelectedContig.pickle
def read_integration_sites(
    searchhpv_dir,
    sample
):
    pickle_file = os.path.join(
        searchhpv_dir,
        f"{sample}_hpv16",
        "call_fusion_virus",
        "filteredSelectedContig.pickle"
    )

    if not os.path.isfile(pickle_file):
        print(
            f"[WARNING] Missing integration result: "
            f"{pickle_file}"
        )
        return None

    with open(pickle_file, "rb") as input_file:
        integration_result = pickle.load(
            input_file
        )

    if isinstance(integration_result, dict):
        raw_sites = list(
            integration_result.keys()
        )

    elif isinstance(
        integration_result,
        (list, tuple, set)
    ):
        raw_sites = list(integration_result)

    else:
        print(
            f"[WARNING] Unsupported pickle format "
            f"for {sample}: "
            f"{type(integration_result)}"
        )
        return None

    unique_sites = {}

    for raw_site in raw_sites:
        fields = str(raw_site).split(".")

        if len(fields) < 2:
            print(
                f"[WARNING] Cannot parse site "
                f"for {sample}: {raw_site}"
            )
            continue

        chromosome = normalize_chromosome(
            fields[0]
        )

        try:
            position = int(fields[1])
        except ValueError:
            print(
                f"[WARNING] Invalid position "
                f"for {sample}: {raw_site}"
            )
            continue

        key = (chromosome, position)

        unique_sites[key] = {
            "chromosome": chromosome,
            "position": position
        }

    integration_sites = list(
        unique_sites.values()
    )

    print(
        f"[INFO] {sample}: "
        f"{len(integration_sites)} "
        f"unique integration sites"
    )

    return integration_sites


# split sorted sites where the gap to the previous site > gap_bp
def cluster_sites_by_gap(
    integration_sites,
    gap_bp
):
    sites_by_chromosome = {}

    for site in integration_sites:
        chromosome = site["chromosome"]
        position = site["position"]

        sites_by_chromosome.setdefault(
            chromosome,
            []
        ).append(position)

    clustered_sites = {}

    for chromosome, positions in (
        sites_by_chromosome.items()
    ):
        positions = sorted(set(positions))

        if not positions:
            continue

        clusters = []

        current_cluster = [positions[0]]

        for previous, position in zip(
            positions[:-1],
            positions[1:]
        ):
            if position - previous > gap_bp:
                clusters.append(current_cluster)
                current_cluster = [position]

            else:
                current_cluster.append(position)

        clusters.append(current_cluster)

        clustered_sites[
            chromosome
        ] = clusters

    return clustered_sites


def find_depth_file(
    sample_depth_directory,
    chromosome,
    position
):
    candidates = [
        os.path.join(
            sample_depth_directory,
            f"{position}_read_depth.txt"
        ),
        os.path.join(
            sample_depth_directory,
            f"{chromosome}.{position}_read_depth.txt"
        ),
        os.path.join(
            sample_depth_directory,
            f"{chromosome}_{position}_read_depth.txt"
        )
    ]

    for candidate in candidates:
        if os.path.isfile(candidate):
            return candidate

    return None


# max normalized depth in the +/-50 bp window
def read_maximum_overall_cn(depth_file):
    if depth_file is None:
        return None

    normalized_depths = []

    with open(depth_file) as input_file:
        input_file.readline()

        for row in input_file:
            row = row.strip()

            if not row:
                continue

            fields = row.split("\t")

            if len(fields) < 3:
                continue

            try:
                normalized_depth = float(
                    fields[2]
                )
            except ValueError:
                continue

            normalized_depths.append(
                normalized_depth
            )

    if not normalized_depths:
        return None

    return max(normalized_depths)


# add breakpoint CN and depth CN to every site
def annotate_clusters(
    sample,
    clusters,
    sample_depth_directory,
    split_read_cn
):
    annotated_clusters = {}
    missing_value_count = 0

    for chromosome, chromosome_clusters in (
        clusters.items()
    ):
        annotated_clusters[chromosome] = []

        for cluster in chromosome_clusters:
            annotated_cluster = []

            for position in cluster:
                key = (chromosome, position)

                breakpoint_cn = (
                    split_read_cn.get(key)
                )

                depth_file = find_depth_file(
                    sample_depth_directory,
                    chromosome,
                    position
                )

                overall_cn = (
                    read_maximum_overall_cn(
                        depth_file
                    )
                )

                if breakpoint_cn is None:
                    missing_value_count += 1

                    print(
                        f"[WARNING] {sample}: missing "
                        f"split-read CN for "
                        f"{chromosome}:{position}"
                    )

                if overall_cn is None:
                    missing_value_count += 1

                    print(
                        f"[WARNING] {sample}: missing "
                        f"read-depth CN for "
                        f"{chromosome}:{position}"
                    )

                annotated_cluster.append(
                    {
                        "chromosome":
                            chromosome,
                        "position":
                            position,
                        "breakpoint_cn":
                            breakpoint_cn,
                        "overall_cn":
                            overall_cn,
                        "depth_file":
                            depth_file
                    }
                )

            annotated_clusters[
                chromosome
            ].append(annotated_cluster)

    return (
        annotated_clusters,
        missing_value_count
    )


# cluster is Type2 if: >1 site, round(max sp CN) > 1, round(max depth CN) > 2
def identify_duplication_structures(
    annotated_clusters
):
    duplication_structures = []

    for chromosome, clusters in (
        annotated_clusters.items()
    ):
        for cluster in clusters:
            if len(cluster) <= CLUSTER_SIZE_CUTOFF:
                continue

            breakpoint_values = [
                site["breakpoint_cn"]
                for site in cluster
                if site["breakpoint_cn"] is not None
            ]

            overall_values = [
                site["overall_cn"]
                for site in cluster
                if site["overall_cn"] is not None
            ]

            if not breakpoint_values or not overall_values:
                continue

            positions = [
                site["position"]
                for site in cluster
            ]

            cluster_span_bp = (
                max(positions) - min(positions)
            )

            raw_maximum_breakpoint_cn = max(
                breakpoint_values
            )

            raw_maximum_overall_cn = max(
                overall_values
            )

            maxSP = np.round(
                raw_maximum_breakpoint_cn
            )

            maxSur = np.round(
                raw_maximum_overall_cn
            )

            if (
                maxSP > BREAKPOINT_CN_CUTOFF
                and maxSur > OVERALL_CN_CUTOFF
            ):
                duplication_structures.append(
                    {
                        "chromosome":
                            chromosome,
                        "sites":
                            cluster,
                        "cluster_span_bp":
                            cluster_span_bp,
                        "raw_maximum_breakpoint_cn":
                            raw_maximum_breakpoint_cn,
                        "rounded_maximum_breakpoint_cn":
                            float(maxSP),
                        "raw_maximum_overall_cn":
                            raw_maximum_overall_cn,
                        "rounded_maximum_overall_cn":
                            float(maxSur)
                    }
                )

    return duplication_structures


if not os.path.isfile(SAMPLE_LIST_FILE):
    raise FileNotFoundError(
        f"Sample list not found: "
        f"{SAMPLE_LIST_FILE}"
    )

if not os.path.isfile(READ_DEPTH_SUMMARY):
    raise FileNotFoundError(
        f"readDepthAll.txt not found: "
        f"{READ_DEPTH_SUMMARY}"
    )

os.makedirs(
    INTEGRATION_TYPE_DIR,
    exist_ok=True
)

os.makedirs(
    CLUSTER_READ_DEPTH_DIR,
    exist_ok=True
)


samples = read_sample_list(
    SAMPLE_LIST_FILE
)

map2k4_depth = (
    load_map2k4_average_depth(
        READ_DEPTH_SUMMARY
    )
)


# main
sp_summary_rows = []
sample_output = []
structure_output = []

for sample in samples:
    print("=" * 70)
    print(f"Processing sample: {sample}")

    if sample not in map2k4_depth:
        print(
            f"[WARNING] No MAP2K4 average "
            f"depth for {sample}"
        )

        sp_summary_rows.append(
            {
                "sample":
                    sample,
                "status":
                    "Missing MAP2K4 depth",
                "map2k4_average_depth":
                    "",
                "rows_written":
                    0,
                "invalid_rows":
                    0,
                "sp_ins_file":
                    ""
            }
        )

        sample_output.append(
            {
                "sample":
                    sample,
                "integration_count":
                    "",
                "duplication_structure_count":
                    "",
                "has_duplication_structure":
                    "Unknown",
                "integration_type":
                    "Not classified",
                "missing_value_count":
                    ""
            }
        )
        continue

    # sp_ins.txt
    (
        sp_file,
        rows_written,
        invalid_rows
    ) = generate_sp_ins(
        sample=sample,
        searchhpv_dir=SEARCHHPV_DIR,
        output_parent_directory=
            CLUSTER_READ_DEPTH_DIR,
        map2k4_average_depth=
            map2k4_depth[sample]
    )

    if sp_file is None:
        sp_status = (
            "Missing genome_fusion.sort.txt"
        )
    else:
        sp_status = "Finished"

    sp_summary_rows.append(
        {
            "sample":
                sample,
            "status":
                sp_status,
            "map2k4_average_depth":
                map2k4_depth[sample],
            "rows_written":
                rows_written,
            "invalid_rows":
                invalid_rows,
            "sp_ins_file":
                sp_file if sp_file else ""
        }
    )

    if sp_file is None:
        sample_output.append(
            {
                "sample":
                    sample,
                "integration_count":
                    "",
                "duplication_structure_count":
                    "",
                "has_duplication_structure":
                    "Unknown",
                "integration_type":
                    "Not classified",
                "missing_value_count":
                    ""
            }
        )
        continue


    split_read_cn = read_split_read_cn(
        sp_file
    )

    if split_read_cn is None:
        sample_output.append(
            {
                "sample":
                    sample,
                "integration_count":
                    "",
                "duplication_structure_count":
                    "",
                "has_duplication_structure":
                    "Unknown",
                "integration_type":
                    "Not classified",
                "missing_value_count":
                    ""
            }
        )
        continue


    integration_sites = read_integration_sites(
        SEARCHHPV_DIR,
        sample
    )

    if integration_sites is None:
        sample_output.append(
            {
                "sample":
                    sample,
                "integration_count":
                    "",
                "duplication_structure_count":
                    "",
                "has_duplication_structure":
                    "Unknown",
                "integration_type":
                    "Not classified",
                "missing_value_count":
                    ""
            }
        )
        continue

    if len(integration_sites) == 0:
        sample_output.append(
            {
                "sample":
                    sample,
                "integration_count":
                    0,
                "duplication_structure_count":
                    0,
                "has_duplication_structure":
                    "No",
                "integration_type":
                    "Type0",
                "missing_value_count":
                    0
            }
        )
        continue

    # cluster
    clusters = cluster_sites_by_gap(
        integration_sites,
        CLUSTER_GAP_BP
    )

    sample_depth_directory = os.path.join(
        CLUSTER_READ_DEPTH_DIR,
        sample
    )

    if not os.path.isdir(
        sample_depth_directory
    ):
        print(
            f"[WARNING] Missing clusterReadDepth "
            f"directory: {sample_depth_directory}"
        )

        sample_output.append(
            {
                "sample":
                    sample,
                "integration_count":
                    len(integration_sites),
                "duplication_structure_count":
                    "",
                "has_duplication_structure":
                    "Unknown",
                "integration_type":
                    "Not classified",
                "missing_value_count":
                    ""
            }
        )
        continue


    (
        annotated_clusters,
        missing_value_count
    ) = annotate_clusters(
        sample=sample,
        clusters=clusters,
        sample_depth_directory=
            sample_depth_directory,
        split_read_cn=split_read_cn
    )


    duplication_structures = (
    identify_duplication_structures(
        annotated_clusters
    )
    )

    number_of_structures = len(
        duplication_structures
    )

    has_duplication_structure = (
        number_of_structures > 0
    )

    if len(integration_sites) == 0:
        integration_type = "Type0"
        has_structure_label = "No"

    elif has_duplication_structure:
        integration_type = "Type2"
        has_structure_label = "Yes"

    elif missing_value_count > 0:
        integration_type = "Not classified"
        has_structure_label = "Unknown"

    else:
        integration_type = "Type1"
        has_structure_label = "No"

    sample_output.append(
        {
            "sample": sample,
            "integration_count": len(integration_sites),
            "duplication_structure_count": number_of_structures,
            "has_duplication_structure": has_structure_label,
            "integration_type": integration_type,
            "missing_value_count": missing_value_count
        }
    )


    for structure_number, structure in enumerate(
        duplication_structures,
        start=1
    ):
        sites = structure["sites"]

        positions = [
            site["position"]
            for site in sites
        ]

        def format_cn(value):
            return "NA" if value is None else f"{value:.6f}"

        breakpoint_cn_by_site = [
            (
                f"{site['position']}:"
                f"{format_cn(site['breakpoint_cn'])}"
            )
            for site in sites
        ]

        overall_cn_by_site = [
            (
                f"{site['position']}:"
                f"{format_cn(site['overall_cn'])}"
            )
            for site in sites
        ]

        structure_output.append(
            {
                "sample":
                    sample,
                "structure_number":
                    structure_number,
                "chromosome":
                    structure["chromosome"],
                "integration_count":
                    len(sites),
                "first_position":
                    min(positions),
                "last_position":
                    max(positions),
                "cluster_span_bp":
                    structure[
                        "cluster_span_bp"
                    ],
                "integration_positions":
                    ";".join(
                        map(str, positions)
                    ),
                "breakpoint_cn_by_site":
                    ";".join(
                        breakpoint_cn_by_site
                    ),
                "overall_cn_by_site":
                    ";".join(
                        overall_cn_by_site
                    ),
                "raw_maximum_breakpoint_cn":
                    structure[
                        "raw_maximum_breakpoint_cn"
                    ],
                "rounded_maximum_breakpoint_cn":
                    structure[
                        "rounded_maximum_breakpoint_cn"
                    ],
                "raw_maximum_overall_cn":
                    structure[
                        "raw_maximum_overall_cn"
                    ],
                "rounded_maximum_overall_cn":
                    structure[
                        "rounded_maximum_overall_cn"
                    ]
            }
        )

    print(
        f"[RESULT] {sample}: "
        f"type = {integration_type}; "
        f"structures = {number_of_structures}; "
        f"missing values = "
        f"{missing_value_count}"
    )


# write output tables
sp_summary_columns = [
    "sample",
    "status",
    "map2k4_average_depth",
    "rows_written",
    "invalid_rows",
    "sp_ins_file"
]

with open(
    SP_GENERATION_SUMMARY,
    "w",
    newline=""
) as output_file:
    writer = csv.DictWriter(
        output_file,
        fieldnames=sp_summary_columns
    )

    writer.writeheader()
    writer.writerows(sp_summary_rows)


sample_columns = [
    "sample",
    "integration_count",
    "duplication_structure_count",
    "has_duplication_structure",
    "integration_type",
    "missing_value_count"
]

with open(
    OUTPUT_SAMPLE_FILE,
    "w",
    newline=""
) as output_file:
    writer = csv.DictWriter(
        output_file,
        fieldnames=sample_columns
    )

    writer.writeheader()
    writer.writerows(sample_output)


structure_columns = [
    "sample",
    "structure_number",
    "chromosome",
    "integration_count",
    "first_position",
    "last_position",
    "cluster_span_bp",
    "integration_positions",
    "breakpoint_cn_by_site",
    "overall_cn_by_site",
    "raw_maximum_breakpoint_cn",
    "rounded_maximum_breakpoint_cn",
    "raw_maximum_overall_cn",
    "rounded_maximum_overall_cn"
]

with open(
    OUTPUT_STRUCTURE_FILE,
    "w",
    newline=""
) as output_file:
    writer = csv.DictWriter(
        output_file,
        fieldnames=structure_columns
    )

    writer.writeheader()
    writer.writerows(structure_output)


print("=" * 70)
print("All samples finished.")
print(f"sp_ins summary: {SP_GENERATION_SUMMARY}")
print(f"Sample classification: {OUTPUT_SAMPLE_FILE}")
print(f"Structure details: {OUTPUT_STRUCTURE_FILE}")