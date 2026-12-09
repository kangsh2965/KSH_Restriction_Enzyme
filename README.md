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

본 프로젝트는 DNA와 플라스미드의 기본 개념부터 제한효소의 작용 원리, In Silico 분석 방법 및 실제 분석 결과까지 단계별로 구성되어 있다.

### 01. DNA and Plasmid

DNA와 플라스미드의 기본적인 구조 및 특징을 설명한다.

- [01. DNA](01.%20DNA%20and%20Plasmid/01.%20DNA.md)
- [02. Plasmid](01.%20DNA%20and%20Plasmid/02.%20Plasmid.md)

### 02. Restriction Enzymes

제한효소의 기본 개념과 DNA 인식 및 절단 원리, 절단 위치와 절편 분석 방법을 설명한다.

- [01. Restriction Enzyme](02.%20Restriction%20Enzymes/01.%20Restriction%20Enzyme.md)
- [02. Restriction Enzyme Mechanism](02.%20Restriction%20Enzymes/02.%20Restriction%20Enzyme%20Mechanism.md)
- [03. Restriction Sites and Fragments](02.%20Restriction%20Enzymes/03.%20Restriction%20Sites%20and%20Fragments.md)
- [04. In Silico Analysis](02.%20Restriction%20Enzymes/04.%20In%20Silico%20Analysis.md)

### 03. Analysis

실제 프로젝트의 분석 방법과 결과, 분석의 한계 및 참고문헌을 정리한다.

- [01. Analysis Method](03.%20Analysis/01.%20Analysis%20Method.md)
- [02. Results and Interpretation](03.%20Analysis/02.%20Results%20and%20Interpretation.md)
- [03. Limitation and References](03.%20Analysis/03.%20Limitation%20and%20References.md)

## 4. Analysis Information

| Category | Description |
|---|---|
| Analysis Target | Bacterial plasmids |
| Number of Plasmids | 30 |
| Data Source | NCBI |
| Sequence Format | FASTA, GenBank |
| DNA Topology | Circular DNA |
| Analysis Method | In Silico Analysis |
| Programming Language | Python |

### Restriction Enzymes

본 프로젝트에서는 다음 세 가지 제한효소를 사용하였다.

| Restriction Enzyme | Recognition Sequence |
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

| Restriction Enzyme | Total Cut Sites | Average Cut Sites per Plasmid |
|---|---:|---:|
| EcoRI | 138 | 4.60 |
| BamHI | 98 | 3.27 |
| HindIII | 147 | 4.90 |

HindIII는 전체 절단 횟수가 147회로 가장 많았으며, BamHI는 98회로 가장 적었다.

또한 플라스미드 길이 차이를 고려한 절단 부위 밀도에서도 제한효소별 차이가 확인되었다.

이러한 결과는 동일한 제한효소를 적용하더라도 플라스미드의 DNA 염기서열에 따라 서로 다른 절단 패턴이 나타날 수 있음을 보여준다.

## 7. Tools and Libraries

본 프로젝트에서는 다음 도구와 Python 라이브러리를 사용하였다.

| Tool / Library | Purpose |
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

---

**Project:** Plasmid Restriction Enzyme Analysis  
**Method:** Python-based In Silico Analysis  
**Database:** NCBI
