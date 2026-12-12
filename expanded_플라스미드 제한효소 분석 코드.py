import os
import time
import io
import pandas as pd
import matplotlib.pyplot as plt

from Bio import Entrez, SeqIO
from Bio.Seq import UndefinedSequenceError


# =========================================================
# 1. 기본 설정
# =========================================================

# NCBI 사용을 위해 본인의 이메일 주소 입력
Entrez.email = "ksehyaa@naver.com"

# NCBI API Key가 있다면 입력
# 없으면 None으로 둔다.
Entrez.api_key = None

SPECIES = [
    "Escherichia coli",
    "Klebsiella pneumoniae",
    "Salmonella enterica",
    "Pseudomonas aeruginosa",
    "Acinetobacter baumannii",
    "Staphylococcus aureus",
    "Enterococcus faecium",
    "Enterococcus faecalis",
    "Bacillus cereus",
    "Vibrio cholerae"
]

MAX_PER_SPECIES = 100

ENZYMES = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT"
}

BASE_DIR = "Plasmid_Restriction_Analysis"
INPUT_DIR = os.path.join(BASE_DIR, "01_Input_Data")
RESULT_DIR = os.path.join(BASE_DIR, "02_Results")
GRAPH_DIR = os.path.join(RESULT_DIR, "Graphs")

for folder in [INPUT_DIR, RESULT_DIR, GRAPH_DIR]:
    os.makedirs(folder, exist_ok=True)


# =========================================================
# 2. NCBI에서 플라스미드 검색
# =========================================================

def search_plasmid_ids(species):

    query = f'"{species}"[Organism] AND plasmid[Title]'

    with Entrez.esearch(
        db="nuccore",
        term=query,
        retmax=10000,
        sort="relevance"
    ) as handle:

        result = Entrez.read(handle)

    return result["IdList"]


# =========================================================
# 3. 원형 플라스미드 여부 확인
# =========================================================

def is_plasmid_record(record):

    # 원형 DNA인지 확인
    topology = record.annotations.get("topology", "").lower()

    if topology != "circular":
        return False

    # GenBank 주석에서 plasmid 정보 확인
    has_plasmid_qualifier = False

    for feature in record.features:

        if feature.type == "source":
            if "plasmid" in feature.qualifiers:
                has_plasmid_qualifier = True
                break

    # 레코드 설명에 plasmid가 포함된 경우도 확인
    description_has_plasmid = (
        "plasmid" in record.description.lower()
    )

    return has_plasmid_qualifier or description_has_plasmid


# =========================================================
# 4. 종별 최대 100개 플라스미드 다운로드
# =========================================================

def download_plasmids():

    all_records = []
    metadata = []
    seen_accessions = set()

    for species in SPECIES:

        print(f"\nSearching: {species}")

        ids = search_plasmid_ids(species)

        print(f"NCBI search results: {len(ids)}")

        selected_count = 0

        # NCBI 요청을 여러 개의 작은 묶음으로 나눈다.
        for start in range(0, len(ids), 20):

            if selected_count >= MAX_PER_SPECIES:
                break

            batch_ids = ids[start:start + 20]

            try:
                with Entrez.efetch(
                    db="nuccore",
                    id=",".join(batch_ids),
                    rettype="gb",
                    retmode="text"
                ) as handle:

                    records = list(
                        SeqIO.parse(handle, "genbank")
                    )

            except Exception as error:
                print("Download error:", error)
                time.sleep(2)
                continue

            for record in records:

                if selected_count >= MAX_PER_SPECIES:
                    break

                accession = record.id

                if accession in seen_accessions:
                    continue

                if not is_plasmid_record(record):
                    continue

                try:
                    sequence = str(record.seq).upper()
                except UndefinedSequenceError:
                    print(f"Skipping undefined sequence: {record.id}")
                    continue

                if not sequence:
                    continue

                # A, T, G, C 이외의 문자가 포함된 서열은
                # 분석 대상에서 제외한다.
                if set(sequence) - set("ATGC"):
                    continue

                seen_accessions.add(accession)
                all_records.append(record)

                organism = record.annotations.get(
                    "organism", species
                )

                plasmid_name = record.description

                metadata.append({
                    "species_group": species,
                    "organism": organism,
                    "accession": accession,
                    "plasmid_name": plasmid_name,
                    "length_bp": len(sequence),
                    "topology": record.annotations.get(
                        "topology", ""
                    ),
                    "source_database": "NCBI Nucleotide"
                })

                selected_count += 1

            time.sleep(0.4)

        print(
            f"Selected circular plasmids: "
            f"{selected_count}/{MAX_PER_SPECIES}"
        )

    # FASTA 저장
    fasta_path = os.path.join(
        INPUT_DIR, "plasmids_1000.fasta"
    )

    SeqIO.write(all_records, fasta_path, "fasta")

    # GenBank 저장
    gb_path = os.path.join(
        INPUT_DIR, "plasmids_1000.gb"
    )

    SeqIO.write(all_records, gb_path, "genbank")

    # metadata 저장
    metadata_df = pd.DataFrame(metadata)

    metadata_path = os.path.join(
        INPUT_DIR, "plasmid_metadata.csv"
    )

    metadata_df.to_csv(
        metadata_path,
        index=False,
        encoding="utf-8-sig"
    )

    print("\nDownload completed.")
    print("Total selected plasmids:", len(all_records))

    return all_records, metadata_df


# =========================================================
# 5. 제한효소 인식 위치 탐색
# =========================================================

def find_restriction_sites(sequence, recognition_site):

    sequence_length = len(sequence)
    site_length = len(recognition_site)

    # 원형 DNA의 끝과 시작이 이어지는 경우도 탐색
    extended_sequence = (
        sequence + sequence[:site_length - 1]
    )

    positions = []
    start = 0

    while True:

        position = extended_sequence.find(
            recognition_site, start
        )

        if position == -1:
            break

        if position < sequence_length:
            positions.append(position)

        # 중복되는 인식 부위도 탐색
        start = position + 1

    return sorted(set(positions))


# =========================================================
# 6. 원형 플라스미드의 예상 절편 길이 계산
# =========================================================

def calculate_fragments(sequence_length, cut_positions):

    cut_positions = sorted(cut_positions)

    cut_count = len(cut_positions)

    # 절단 부위가 없으면 원형 DNA 전체가 하나의 조각
    if cut_count == 0:
        return [sequence_length]

    # 절단 부위가 1개이면 선형화된 DNA 조각 1개
    if cut_count == 1:
        return [sequence_length]

    fragments = []

    for i in range(cut_count - 1):

        fragment_length = (
            cut_positions[i + 1] - cut_positions[i]
        )

        fragments.append(fragment_length)

    # 마지막 절단 위치에서 첫 절단 위치까지의 길이
    wrap_fragment = (
        sequence_length
        - cut_positions[-1]
        + cut_positions[0]
    )

    fragments.append(wrap_fragment)

    return fragments


# =========================================================
# 7. 전체 플라스미드 제한효소 분석
# =========================================================

def analyze_plasmids(records, metadata_df):

    summary_rows = []
    count_rows = []
    density_rows = []
    fragment_rows = []

    metadata_lookup = metadata_df.set_index(
        "accession"
    ).to_dict("index")

    for record in records:

        if record.seq is None or not record.seq.defined:
            print(f"Skipping undefined sequence: {record.id}")
            continue

        sequence = str(record.seq).upper()
        length = len(sequence)
        accession = record.id

        species = metadata_lookup[accession][
            "species_group"
        ]

        summary = {
            "species": species,
            "accession": accession,
            "length_bp": length
        }

        for enzyme, recognition_site in ENZYMES.items():

            positions = find_restriction_sites(
                sequence,
                recognition_site
            )

            cut_count = len(positions)

            density = cut_count / (length / 1000)

            fragments = calculate_fragments(
                length,
                positions
            )

            summary[f"{enzyme}_cuts"] = cut_count
            summary[f"{enzyme}_density_sites_per_kb"] = density

            count_rows.append({
                "species": species,
                "accession": accession,
                "enzyme": enzyme,
                "cut_count": cut_count
            })

            density_rows.append({
                "species": species,
                "accession": accession,
                "enzyme": enzyme,
                "length_bp": length,
                "cut_count": cut_count,
                "density_sites_per_kb": density
            })

            for fragment_number, fragment_length in enumerate(
                fragments, start=1
            ):

                fragment_rows.append({
                    "species": species,
                    "accession": accession,
                    "enzyme": enzyme,
                    "fragment_number": fragment_number,
                    "fragment_length_bp": fragment_length
                })

        summary_rows.append(summary)

    summary_df = pd.DataFrame(summary_rows)
    count_df = pd.DataFrame(count_rows)
    density_df = pd.DataFrame(density_rows)
    fragment_df = pd.DataFrame(fragment_rows)

    return summary_df, count_df, density_df, fragment_df


# =========================================================
# 8. 세균 종별 분석 결과 집계
# =========================================================

def summarize_by_species(
    summary_df,
    density_df,
    fragment_df
):

    results = []

    for species in SPECIES:

        species_summary = summary_df[
            summary_df["species"] == species
        ]

        if species_summary.empty:
            continue

        for enzyme in ENZYMES:

            cut_column = f"{enzyme}_cuts"

            density_column = (
                f"{enzyme}_density_sites_per_kb"
            )

            cuts = species_summary[cut_column]

            densities = species_summary[density_column]

            species_fragments = fragment_df[
                (fragment_df["species"] == species)
                & (fragment_df["enzyme"] == enzyme)
            ]["fragment_length_bp"]

            results.append({

                "species": species,
                "enzyme": enzyme,

                "plasmid_count": len(species_summary),

                "mean_cut_count": cuts.mean(),

                "median_cut_count": cuts.median(),

                "mean_density_sites_per_kb": (
                    densities.mean()
                ),

                "median_density_sites_per_kb": (
                    densities.median()
                ),

                "no_cut_count": (cuts == 0).sum(),

                "no_cut_fraction": (
                    (cuts == 0).sum()
                    / len(cuts)
                ),

                "mean_fragment_length_bp": (
                    species_fragments.mean()
                ),

                "median_fragment_length_bp": (
                    species_fragments.median()
                )

            })

    return pd.DataFrame(results)


# =========================================================
# 9. CSV 결과 저장
# =========================================================

def save_results(
    summary_df,
    count_df,
    density_df,
    fragment_df,
    species_df
):

    files = {
        "restriction_summary.csv": summary_df,
        "cut_count_table.csv": count_df,
        "density_table.csv": density_df,
        "fragment_lengths.csv": fragment_df,
        "species_summary.csv": species_df
    }

    for filename, dataframe in files.items():

        path = os.path.join(RESULT_DIR, filename)

        dataframe.to_csv(
            path,
            index=False,
            encoding="utf-8-sig"
        )

        print("Saved:", path)


# =========================================================
# 10. 분석 결과 그래프
# =========================================================

def make_graphs(summary_df, density_df, fragment_df):

    # 10-1. 종별 평균 절단 횟수
    count_data = []

    for enzyme in ENZYMES:

        column = f"{enzyme}_cuts"

        means = summary_df.groupby("species")[
            column
        ].mean()

        for species, value in means.items():

            count_data.append({
                "species": species,
                "enzyme": enzyme,
                "mean_cuts": value
            })

    count_plot_df = pd.DataFrame(count_data)

    count_pivot = count_plot_df.pivot(
        index="species",
        columns="enzyme",
        values="mean_cuts"
    )

    ax = count_pivot.plot(
        kind="bar",
        figsize=(14, 7)
    )

    ax.set_ylabel("Mean restriction site count")
    ax.set_xlabel("Bacterial species")
    ax.set_title("Mean Restriction Site Count by Species")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()

    plt.savefig(
        os.path.join(GRAPH_DIR, "01_species_cut_counts.png"),
        dpi=300
    )

    plt.close()

    # 10-2. 종별 평균 절단 부위 밀도
    density_pivot = density_df.pivot_table(
        index="species",
        columns="enzyme",
        values="density_sites_per_kb",
        aggfunc="mean"
    )

    ax = density_pivot.plot(
        kind="bar",
        figsize=(14, 7)
    )

    ax.set_ylabel("Mean restriction sites per kb")
    ax.set_xlabel("Bacterial species")
    ax.set_title("Restriction Site Density by Species")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()

    plt.savefig(
        os.path.join(
            GRAPH_DIR,
            "02_species_restriction_density.png"
        ),
        dpi=300
    )

    plt.close()

    # 10-3. 제한효소별 예상 절편 길이 분포
    plt.figure(figsize=(10, 7))

    for enzyme in ENZYMES:

        values = fragment_df[
            fragment_df["enzyme"] == enzyme
        ]["fragment_length_bp"]

        plt.hist(
            values,
            bins=50,
            alpha=0.5,
            label=enzyme
        )

    plt.xlabel("Fragment length (bp)")
    plt.ylabel("Frequency")
    plt.title("Predicted DNA Fragment Length Distribution")
    plt.legend()
    plt.tight_layout()

    plt.savefig(
        os.path.join(
            GRAPH_DIR,
            "03_fragment_distribution.png"
        ),
        dpi=300
    )

    plt.close()

    print("Graphs saved.")


# =========================================================
# 11. 전체 실행
# =========================================================

def main():

    print("Starting plasmid data collection...")

    records, metadata_df = download_plasmids()

    if not records:
        print("No plasmid records were collected.")
        return

    print("\nStarting restriction enzyme analysis...")

    (
        summary_df,
        count_df,
        density_df,
        fragment_df
    ) = analyze_plasmids(records, metadata_df)

    species_df = summarize_by_species(
        summary_df,
        density_df,
        fragment_df
    )

    save_results(
        summary_df,
        count_df,
        density_df,
        fragment_df,
        species_df
    )

    make_graphs(
        summary_df,
        density_df,
        fragment_df
    )

    print("\nAnalysis completed.")
    print("Total plasmids analyzed:", len(records))
    print("Species represented:", summary_df["species"].nunique())


if __name__ == "__main__":
    main()