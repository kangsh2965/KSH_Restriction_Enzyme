python --version
from pathlib import Path
import sys
import pandas as pd
import matplotlib.pyplot as plt
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Restriction import EcoRI, BamHI, HindIII

BASE = Path(__file__).resolve().parent
FASTA_DIR = BASE / "input_fasta"
META_FILE = BASE / "metadata.csv"
OUT = BASE / "results"
ENZYMES = {"EcoRI": EcoRI, "BamHI": BamHI, "HindIII": HindIII}


def read_fasta(path):
    records = list(SeqIO.parse(path, "fasta"))
    if len(records) != 1:
        raise ValueError(f"{path.name}: FASTA 레코드는 파일당 1개여야 합니다. 현재 {len(records)}개")
    rec = records[0]
    seq = str(rec.seq).upper()
    invalid = set(seq) - set("ACGTN")
    if not seq or invalid:
        raise ValueError(f"{path.name}: 빈 서열 또는 잘못된 염기 {sorted(invalid)}")
    return rec.id, seq


def cut_positions(seq, enzyme, topology):
    # Biopython은 절단 위치를 1-based 좌표로 반환한다.
    positions = sorted(int(x) for x in enzyme.search(Seq(seq), linear=(topology == "linear")))
    # 절편 계산을 위해 0-based 경계 좌표로 변환
    boundaries = sorted({x - 1 for x in positions})
    return positions, boundaries


def fragments(length, cuts, topology):
    cuts = sorted(set(cuts))
    if not cuts:
        return [length]
    if topology == "linear":
        points = [0] + cuts + [length]
        result = [points[i + 1] - points[i] for i in range(len(points) - 1)]
    else:
        result = [cuts[i + 1] - cuts[i] for i in range(len(cuts) - 1)]
        result.append(length - cuts[-1] + cuts[0])
    result = sorted((x for x in result if x > 0), reverse=True)
    if sum(result) != length:
        raise ValueError(f"절편 길이 합계 오류: {sum(result)} != {length}")
    return result


def basic_tests():
    assert fragments(100, [], "circular") == [100]
    assert fragments(100, [20], "circular") == [100]
    assert sorted(fragments(100, [20, 70], "circular")) == [50, 50]
    assert sorted(fragments(100, [20, 70], "linear")) == [20, 30, 50]
    assert EcoRI.search(Seq("GAATTC"), linear=True)
    print("[통과] 기본 절편 계산 및 EcoRI 인식 서열 테스트")


def main():
    FASTA_DIR.mkdir(exist_ok=True)
    files = sorted(list(FASTA_DIR.glob("*.fasta")) +
                   list(FASTA_DIR.glob("*.fa")) +
                   list(FASTA_DIR.glob("*.fna")))
    if not files:
        raise FileNotFoundError(f"FASTA 파일을 {FASTA_DIR} 폴더에 넣으세요.")

    # 메타데이터 파일이 없으면 템플릿을 생성하고 종료
    if not META_FILE.exists():
        pd.DataFrame([{
            "file": f.name, "species": "", "plasmid": "",
            "accession": "", "topology": "circular"
        } for f in files]).to_csv(META_FILE, index=False, encoding="utf-8-sig")
        print(f"{META_FILE} 생성됨. 종명, 플라스미드명, accession, topology를 확인해 입력한 뒤 재실행하세요.")
        print("topology는 NCBI 기록에서 확인하고 circular 또는 linear로 입력해야 합니다.")
        return

    meta = pd.read_csv(META_FILE, dtype=str).fillna("")
    required = {"file", "species", "plasmid", "accession", "topology"}
    if not required.issubset(meta.columns):
        raise ValueError(f"metadata.csv에 필요한 열: {sorted(required)}")
    if meta["file"].duplicated().any():
        raise ValueError("metadata.csv에 중복된 file 이름이 있습니다.")
    info = meta.set_index("file").to_dict("index")

    summary, fragment_rows = [], []
    for path in files:
        if path.name not in info:
            raise ValueError(f"metadata.csv에 {path.name} 정보가 없습니다.")
        m = info[path.name]
        topology = m["topology"].strip().lower()
        if topology not in {"circular", "linear"}:
            raise ValueError(f"{path.name}: topology는 circular 또는 linear여야 합니다.")
        if not m["species"].strip() or not m["plasmid"].strip():
            raise ValueError(f"{path.name}: species와 plasmid를 metadata.csv에 입력하세요.")

        record_id, seq = read_fasta(path)
        length = len(seq)
        n_count = seq.count("N")

        for enzyme_name, enzyme in ENZYMES.items():
            sites, cuts = cut_positions(seq, enzyme, topology)
            frag = fragments(length, cuts, topology)
            density = len(sites) / (length / 1000)

            summary.append({
                "file": path.name, "record_id": record_id,
                "species": m["species"], "plasmid": m["plasmid"],
                "accession": m["accession"], "topology": topology,
                "sequence_length_bp": length, "ambiguous_N_count": n_count,
                "enzyme": enzyme_name, "recognition_site_count": len(sites),
                "unique_cut_count": len(cuts), "fragment_count": len(frag),
                "site_density_per_kb": density,
                "cut_positions_biopython_1based": ";".join(map(str, sites)),
                "fragment_lengths_bp": ";".join(map(str, frag))
            })
            for i, size in enumerate(frag, 1):
                fragment_rows.append({
                    "file": path.name, "species": m["species"],
                    "plasmid": m["plasmid"], "enzyme": enzyme_name,
                    "fragment_number": i, "fragment_length_bp": size
                })

        print(f"분석 완료: {m['species']} / {m['plasmid']} ({length:,} bp)")

    df = pd.DataFrame(summary)
    frag_df = pd.DataFrame(fragment_rows)
    OUT.mkdir(exist_ok=True)
    df.to_csv(OUT / "restriction_summary.csv", index=False, encoding="utf-8-sig")
    frag_df.to_csv(OUT / "fragment_lengths.csv", index=False, encoding="utf-8-sig")

    df["sample"] = df["species"] + "\n" + df["plasmid"]
    for value, ylabel, title, filename in [
        ("recognition_site_count", "Number of recognition sites",
         "Restriction enzyme recognition site counts", "site_count_comparison.png"),
        ("site_density_per_kb", "Recognition sites per kb",
         "Restriction site density per kb", "site_density_comparison.png")
    ]:
        table = df.pivot(index="sample", columns="enzyme", values=value)
        table = table.reindex(columns=list(ENZYMES))
        ax = table.plot(kind="bar", figsize=(14, 7))
        ax.set_xlabel("Bacterial species / plasmid")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.legend(title="Restriction enzyme")
        plt.xticks(rotation=60, ha="right")
        plt.tight_layout()
        plt.savefig(OUT / filename, dpi=300)
        plt.close()

    print(f"완료! 결과 폴더: {OUT}")


if __name__ == "__main__":
    basic_tests()
    main()
