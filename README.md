## 플라스미드 30개로 진행한 내용

## 1. Introduction

제한효소(Restriction Enzyme)는 특정 DNA 염기서열을 인식하고 절단하는 효소로, 분자생물학 및 유전자 클로닝 연구에서 널리 활용된다.

본 프로젝트에서는 서로 다른 세균에서 유래한 플라스미드(Plasmid)의 DNA 염기서열을 분석하여 동일한 제한효소에 의해 서로 다른 절단 패턴이 나타나는지 확인하고자 한다.

이를 위해 Python과 Biopython을 이용한 In Silico 분석을 수행하고, 제한효소별 인식 부위의 개수와 밀도, 예상 DNA 절편의 길이를 비교하였다.

## 2. Research Objective

본 프로젝트의 주요 목적은 다음과 같다.

- 서로 다른 세균에서 유래한 플라스미드 DNA 염기서열 비교
- 동일한 제한효소에 의한 플라스미드별 절단 횟수 확인
- 제한효소별 절단 부위 밀도(Cut Site Density) 계산
- 예상 DNA 절편(Fragment)의 개수와 길이 분석
- 제한효소에 따른 플라스미드 절단 패턴 비교

## 3. Project Structure

본 프로젝트는 DNA와 플라스미드의 기본 개념부터 제한효소의 작용 원리, In Silico 분석 방법, Python 코드 및 실제 분석 결과까지 단계별로 구성되어 있다.

### 01. DNA and Plasmid

DNA와 플라스미드의 기본적인 구조 및 특징을 설명한다.

- [01. DNA](<01. DNA and Plasmid/01. DNA.md>)
- [02. Plasmid](<01. DNA and Plasmid/02. Plasmid.md>)

### 02. Restriction Enzymes

제한효소의 기본 개념과 DNA 인식 및 절단 원리, 절단 위치와 절편 분석 방법을 설명한다.

- [01. Restriction Enzyme](<02. Restriction Enzymes/01. Restriction Enzyme.md>)
- [02. Restriction Enzyme Mechanism](<02. Restriction Enzymes/02. Restriction Enzyme Mechanism.md>)
- [03. Restriction Sites and Fragments](<02. Restriction Enzymes/03. Restriction Sites and Fragments.md>)
- [04. In Silico Analysis](<02. Restriction Enzymes/04. In Silico Analysis.md>)

### 03. Analysis

실제 프로젝트의 분석 방법과 결과, 분석의 한계 및 참고문헌을 정리한다.

- [01. Analysis Method](<03. Analysis/01. Analysis Method.md>)
- [02. Results and Interpretation](<03. Analysis/02. Results and Interpretation.md>)
- [03. Limitation and References](<03. Analysis/03. Limitation and References.md>)

### 04. Code and Data

프로젝트에서 사용한 입력 데이터와 분석 결과의 구성 및 활용 방법을 설명한다.

- [01. Input Data](<04. Code and Data/01. Input Data.md>)
- [02. Output Data](<04. Code and Data/02. Output Data.md>)

**Python Analysis Codes**

본 프로젝트에서는 DNA 서열 분석과 결과 시각화를 위해 두 가지 Python 코드를 사용하였다.

- [플라스미드 제한효소 분석 코드.py](./플라스미드%20제한효소%20분석%20코드.py): 플라스미드 DNA 서열에서 제한효소 인식 부위를 탐색하고 절단 횟수, 절단 부위 밀도 및 예상 DNA 절편 길이를 계산한다.
- [make_graphs.py](./make_graphs.py): 분석 결과 CSV 파일을 이용하여 제한효소별 절단 횟수, 절단 부위 밀도 및 예상 DNA 절편 길이 분포 그래프를 생성한다.

## 4. Analysis Information

| 항목 | 내용 |
|---|---|
| 분석 대상 | Bacterial plasmids |
| 초기 분석 플라스미드 수 | 30개 |
| 확장 분석 플라스미드 수 | 최대 1,000개 |
| 분석 대상 세균 종 | 10종 |
| 데이터 출처 | NCBI Nucleotide |
| 서열 파일 형식 | FASTA, GenBank |
| DNA 구조 | Circular DNA |
| 분석 방법 | In Silico Analysis |
| 프로그래밍 언어 | Python |
| 사용 라이브러리 | Biopython, pandas, matplotlib |
| 제한효소 | EcoRI, BamHI, HindIII |
| 분석 항목 | 제한효소 절단 부위 수, 절편 크기, 절단 패턴 |
| 데이터 수집 방법 | NCBI Entrez를 이용한 자동 수집 |
| 데이터 관리 | Git, Git LFS |

### Restriction Enzymes

본 프로젝트에서는 다음 세 가지 제한효소를 사용하였다.

| 제한효소 | 인식 서열 |
|---|---|
| EcoRI | GAATTC |
| BamHI | GGATCC |
| HindIII | AAGCTT |

## 5. Analysis Workflow

전체 분석 과정은 다음과 같다.

1. NCBI 데이터베이스에서 분석 대상 플라스미드 DNA 서열 수집
2. FASTA 및 GenBank 파일을 이용한 DNA 서열 확인
3. Python과 Biopython을 이용한 제한효소 인식 서열 탐색
4. 제한효소별 절단 위치 및 절단 횟수 계산
5. 플라스미드 길이를 고려한 절단 부위 밀도 계산
6. 예상 DNA 절편 길이 계산
7. 분석 결과 정리 및 그래프 시각화
8. 제한효소별 절단 패턴 비교 및 해석

## 6. Results Overview

총 30개의 플라스미드를 분석한 결과, 제한효소별 절단 횟수에 차이가 나타났다.

| 제한효소 | 전체 절단 횟수 | 플라스미드당 평균 절단 횟수 |
|---|---:|---:|
| EcoRI | 138 | 4.60 |
| BamHI | 98 | 3.27 |
| HindIII | 147 | 4.90 |

HindIII는 전체 절단 횟수가 147회로 가장 많았으며, BamHI는 98회로 가장 적었다.

또한 플라스미드 길이 차이를 고려한 절단 부위 밀도에서도 제한효소별 차이가 확인되었다.

이러한 결과는 동일한 제한효소를 적용하더라도 플라스미드의 DNA 염기서열에 따라 서로 다른 절단 패턴이 나타날 수 있음을 보여준다.

## 7. Tools and Libraries

본 프로젝트에서는 다음 도구와 Python 라이브러리를 사용하였다.

| 도구 / 라이브러리 | 주요 기능 |
|---|---|
| Python | Data processing and analysis |
| Biopython | Biological sequence analysis |
| pandas | Data organization and CSV generation |
| matplotlib | Data visualization |
| NCBI | Plasmid sequence database |

## 8. Limitations

본 프로젝트는 실제 제한효소 처리 실험이 아닌 컴퓨터 기반의 In Silico 분석으로 진행되었다.

따라서 분석 결과는 DNA 염기서열에 기반하여 예측한 절단 위치와 DNA 절편 길이를 의미하며, 실제 실험에서의 효소 활성이나 절단 여부를 직접 확인한 것은 아니다.

또한 분석 대상이 30개의 플라스미드로 제한되어 있으므로, 결과를 특정 세균 종 전체의 일반적인 특성으로 확대하여 해석하는 데에는 한계가 있다.

## 9. Expected Significance

본 프로젝트는 서로 다른 세균에서 유래한 플라스미드의 제한효소 절단 패턴을 비교함으로써 DNA 염기서열의 차이가 제한효소 인식 부위의 분포에 어떠한 영향을 미치는지 이해하는 데 목적이 있다.

또한 생물정보학 도구를 활용하여 실제 실험 전에 예상되는 제한효소 절단 결과를 분석할 수 있다는 점에서 의미가 있다.






**━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━**

## 플라스미드 개수를 확장해서 진행한 내용

**Python Analysis Codes**

- [expanded_플라스미드 제한효소 분석 코드.py](./expanded_플라스미드%20제한효소%20분석%20코드.py): 플라스미드 DNA 서열에서 제한효소 인식 부위를 탐색하고 절단 횟수, 절단 부위 밀도 및 예상 DNA 절편 길이를 계산한다.
  
## 10. Expanded Analysis: 1,000 Plasmids

초기 분석을 확장하여 10종의 세균에서 유래한 플라스미드 DNA 서열을 수집하였다.

- 분석 대상: 10종의 세균
- 수집 목표: 종별 최대 100개
- 전체 수집 결과: 1,000개 플라스미드
- 데이터 출처: NCBI Nucleotide
- 수집 방법: Python Entrez 자동 수집
- 저장 형식: FASTA

## 11. Data Analysis Parameters

### 11.1 Restriction Site Frequency

플라스미드의 길이가 서로 다르기 때문에 단순한 절단 횟수만으로 제한효소 인식 서열의 빈도를 비교하기 어렵다.

따라서 플라스미드 길이를 고려하여 1 kb당 제한효소 절단 부위 수를 계산한다.

**Cutting Site Density**

Cutting Site Density = Number of Restriction Sites / Plasmid Length (kb)

이를 통해 플라스미드 크기의 차이를 고려한 제한효소 인식 서열의 분포를 비교할 수 있다.

### 11.2 Restriction Fragment Length

제한효소가 인식 서열을 절단하는 위치를 기준으로 DNA 절편의 크기를 계산한다.

원형 DNA의 경우 마지막 절단 위치와 첫 번째 절단 위치 사이의 구간도 고려해야 한다.

각 절편의 길이를 합산하면 원래 플라스미드 DNA의 전체 길이와 일치해야 한다.

## 12. Expected Output Files

확장 분석이 완료되면 다음과 같은 결과 파일을 생성할 예정이다.

| File Name | Description |
|---|---|
| restriction_summary.csv | 플라스미드별 제한효소 절단 결과 요약 |
| cut_count_table.csv | 제한효소별 절단 횟수 |
| density_table.csv | 플라스미드 길이를 고려한 절단 빈도 |
| fragment_lengths.csv | 제한효소 절단에 따른 DNA 절편 크기 |
| species_summary.csv | 세균 종별 분석 결과 요약 |
| restriction_graphs.png | 제한효소 분석 결과 그래프 |

## 13. Limitations

본 프로젝트는 컴퓨터 기반의 DNA 서열 분석이므로 실제 실험에서 나타나는 모든 변수를 반영하지는 못한다.

### 13.1 In Silico Analysis

본 분석은 DNA 염기서열을 기반으로 제한효소의 인식 부위와 예상 절단 위치를 계산한 것이다.

따라서 실제 제한효소 반응에서 발생할 수 있는 효소 활성 차이나 실험 조건의 영향을 직접적으로 확인할 수 없다.

### 13.2 DNA Methylation

세균의 DNA 메틸화 상태에 따라 일부 제한효소의 절단 활성이 영향을 받을 수 있다.

그러나 본 프로젝트의 기본 분석은 염기서열에 존재하는 제한효소 인식 부위를 기준으로 하므로 메틸화에 따른 실제 절단 여부를 완전히 반영하지 못한다.

### 13.3 Sequence Quality

NCBI 데이터베이스에 등록된 서열이라도 서열의 완전성이나 품질에 차이가 있을 수 있다.

따라서 불완전하거나 유효하지 않은 서열은 분석 결과에 영향을 줄 수 있다.

### 13.4 Plasmid Size

플라스미드마다 DNA 길이가 다르므로 단순 절단 횟수만으로 제한효소 인식 서열의 빈도를 비교하는 데에는 한계가 있다.

이를 보완하기 위해 플라스미드 길이를 고려한 1 kb당 절단 부위 수를 함께 분석한다.

### 13.5 Database Sampling Bias

NCBI에 등록된 플라스미드 데이터는 실제 자연계에 존재하는 모든 플라스미드를 대표하지 않는다.

또한 데이터 수집 조건과 데이터베이스 등록 현황에 따라 특정 세균 종의 플라스미드가 상대적으로 많이 포함될 가능성이 있다.


