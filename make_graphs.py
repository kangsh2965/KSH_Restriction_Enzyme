
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

# ======================================
# 1. 파일 경로 설정
# ======================================

BASE_DIR = Path(__file__).resolve().parent
RESULT_DIR = BASE_DIR

summary_file = RESULT_DIR / "restriction_summary.csv"
fragment_file = RESULT_DIR / "fragment_lengths.csv"

# CSV 불러오기
summary = pd.read_csv(summary_file, encoding="utf-8-sig")
fragments = pd.read_csv(fragment_file, encoding="utf-8-sig")

# ======================================
# 2. 데이터 정리
# ======================================

# 플라스미드의 세균 종 이름 추출
summary["species"] = summary["source_fasta"].str.split(
    " plasmid "
).str[0]

# 제한효소별 절단 횟수 표
cut_table = summary.pivot_table(
    index=["species", "source_fasta", "length_bp"],
    columns="enzyme",
    values="cut_site_count",
    aggfunc="first",
    fill_value=0
).reset_index()

# 절단 부위 밀도 표
density_table = summary.pivot_table(
    index=["species", "source_fasta"],
    columns="enzyme",
    values="cut_sites_per_kb",
    aggfunc="first",
    fill_value=0
).reset_index()

# 결과 표 저장
cut_table.to_csv(
    RESULT_DIR / "cut_count_table.csv",
    index=False,
    encoding="utf-8-sig"
)

density_table.to_csv(
    RESULT_DIR / "density_table.csv",
    index=False,
    encoding="utf-8-sig"
)

# ======================================
# 3. 그래프 1: 제한효소별 절단 횟수
# ======================================

enzymes = ["EcoRI", "BamHI", "HindIII"]

cut_plot = cut_table.set_index("source_fasta")[enzymes]

ax = cut_plot.plot(
    kind="bar",
    figsize=(14, 6)
)

ax.set_title("Restriction Enzyme Cut Counts")
ax.set_xlabel("Plasmid")
ax.set_ylabel("Number of Cut Sites")
plt.xticks(rotation=90)
plt.tight_layout()

plt.savefig(
    RESULT_DIR / "01_cut_counts.png",
    dpi=300
)
plt.close()

# ======================================
# 4. 그래프 2: 제한효소별 절단 부위 밀도
# ======================================

density_plot = density_table.set_index(
    "source_fasta"
)[enzymes]

ax = density_plot.plot(
    kind="bar",
    figsize=(14, 6)
)

ax.set_title("Restriction Site Density")
ax.set_xlabel("Plasmid")
ax.set_ylabel("Cut Sites per kb")
plt.xticks(rotation=90)
plt.tight_layout()

plt.savefig(
    RESULT_DIR / "02_restriction_density.png",
    dpi=300
)
plt.close()

# ======================================
# 5. 그래프 3: DNA 절편 크기 비교
# ======================================

fig, ax = plt.subplots(figsize=(9, 6))

for enzyme in enzymes:
    data = fragments.loc[
        fragments["enzyme"] == enzyme,
        "fragment_length_bp"
    ].dropna()

    if len(data) > 0:
        ax.boxplot(
            data,
            positions=[enzymes.index(enzyme) + 1],
            widths=0.5,
            patch_artist=False
        )

ax.set_xticks([1, 2, 3])
ax.set_xticklabels(enzymes)
ax.set_title("DNA Fragment Length Distribution")
ax.set_xlabel("Restriction Enzyme")
ax.set_ylabel("Fragment Length (bp)")

plt.tight_layout()
plt.savefig(
    RESULT_DIR / "03_fragment_distribution.png",
    dpi=300
)
plt.close()

print("All tables and graphs have been created!")
print("Check the results folder.")
