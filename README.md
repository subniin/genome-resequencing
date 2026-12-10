# genome-resequencing

짧은 read만으로 유전체를 조립하고(de novo), 심어 둔 SNP를 얼마나 찾는지 평가하는 프로젝트입니다. 현재 구현은 C(`c/`)입니다.

## 1. 문제 정의

길이 L인 read M개가 주어졌을 때, read가 나온 길이 N의 서열을 복원합니다.

- 조립기는 read만 입력으로 받습니다. reference는 데이터 생성과 평가에만 씁니다.
- single-end, 정방향 read만 씁니다.
- 설계 프로젝트 PDF는 reference를 아는 상태의 SNP 탐색을 전제합니다. de novo 선택이 과제 의도와 맞는지는 확인하지 않았습니다.

**데이터 생성** (난수 `mt19937_64`, 고정 seed)

- reference: 모든 16-mer가 서로 다른 ACGT 랜덤 서열
- sample: reference에 SNP를 무작위 위치에 치환으로 삽입
- read: sample에서 균등한 시작 위치로 M = N·coverage/L개 추출. 시퀀싱 오류는 염기마다 확률적으로 치환

**평가 지표**

| 지표 | 뜻 |
|---|---|
| 시간 | 조립기 실행 wall time |
| accuracy | 정렬된 contig 염기 중 sample과 같은 비율 |
| SNP recall | 심은 SNP 중 찾은 비율 |
| SNP precision | SNP라고 호출한 것 중 맞은 비율 |
| contig 수, N50 | 조립이 끊긴 정도 |

## 2. 알고리즘

### 2.1 SSAKE 방식 seed-and-extend (`c/ssake.c`)

1. 중복 read를 제거합니다.
2. read의 앞 k글자와 뒤 k글자를 각각 정렬해 색인을 만듭니다 (k = min(o, 32)).
3. 아직 안 쓴 read를 seed로 잡습니다.
4. contig 끝과 o글자 이상 겹치고 다른 글자가 D개 이하인 read를 찾아 붙입니다. 겹침이 긴 것부터 보고, 처음 발견한 read 하나를 씁니다.
5. 붙일 read가 없으면 반대쪽(5')도 같은 방식으로 늘린 뒤 contig를 확정합니다.

색인은 앞(뒤) k글자가 정확히 같은 read만 찾습니다. 그 구간에 오류가 있는 read는 후보에서 빠집니다.

### 2.2 벤치마크: Greedy Overlap (`c/greedy_overlap.c`)

모든 read 쌍의 가장 긴 겹침을 글자를 하나씩 비교해 구하고(brute-force), 겹침이 긴 쌍부터 연결합니다. 사이클이 생기는 연결은 버립니다. 쌍 비교가 M²에 비례합니다.

> 회의록의 "Sliding 방식(Brute-Force)" 벤치마크로 이 방식을 사용했습니다. 팀에서 뜻한 방식과 같은지는 확인이 필요합니다.

## 3. 실험 조건과 결과

### 3.1 기준 조건 (2차 회의)

| N | M | L | coverage | SNP | o | D | repeat | 시퀀싱 오류 |
|---|---|---|---|---|---|---|---|---|
| 100,000 | 10,000 | 100 | 10 | 0.1% (100개) | 50 | 2 | 없음 | 없음 |

한 번에 한 변수만 바꿉니다. 교수님 피드백에 따라 N은 100,000 이하로 두고, 대장균 전체(약 4.65M) 확장은 보류했습니다.

환경: AMD Ryzen 5 7500F, 16GB, Windows 11, gcc `-O2 -std=c11`, 단일 스레드. 원자료는 [`results/meeting.csv`](results/meeting.csv)입니다.

### 3.2 N 변화 (M = N/10)

| N | SSAKE 시간 | Greedy 시간 | accuracy | recall | precision | contig | N50 |
|---|---|---|---|---|---|---|---|
| 10,000 | 0.05s | 0.32s | 1.0 | 1.0 | 1.0 | 9 | 1,367 |
| 20,000 | 0.04s | 1.04s | 1.0 | 1.0 | 1.0 | 13 | 4,163 |
| 50,000 | 0.04s | 6.11s | 1.0 | 1.0 | 1.0 | 45 | 1,578 |
| 100,000 | 0.04s | 25.7s | 1.0 | 1.0 | 1.0 | 76 | 1,976 |

![N](results/meeting_N.png)

### 3.3 SNP 비율 변화

| SNP 비율 | SSAKE 시간 | Greedy 시간 | accuracy | recall | precision | contig (seed 1 / 2 / 3) |
|---|---|---|---|---|---|---|
| 0.1% | 0.04s | 27.7s | 1.0 | 1.0 | 1.0 | 76 / 63 / 63 |
| 0.2% | 0.04s | 26.6s | 1.0 | 1.0 | 1.0 | 69 / 67 / 65 |
| 0.5% | 0.04s | 30.2s | 1.0 | 1.0 | 1.0 | 57 / 71 / 66 |
| 1% | 0.04s | 30.4s | 1.0 | 1.0 (seed 3은 0.999) | 1.0 | 59 / 71 / 62 |
| 2% | 0.07s | 27.4s | 1.0 | 1.0 | 1.0 | 55 / 67 / 78 |

![SNP](results/meeting_snp.png)

SNP 비율은 정확도와 시간에 거의 영향이 없습니다. contig 수는 seed에 따라 55~78로 흩어집니다. SNP 수를 바꾸면 난수 순서가 밀려 read 시작 위치도 달라지므로, contig 수 차이는 SNP의 효과로 볼 수 없습니다. seed 2, 3은 SSAKE만 실행했습니다.

### 3.4 시퀀싱 오류 변화 (D = 2)

| 오류율 | 도구 | 시간 | accuracy | recall | precision | contig | N50 |
|---|---|---|---|---|---|---|---|
| 0 | SSAKE | 0.06s | 1.000 | 1.00 | 1.000 | 76 | 1,976 |
| 0 | Greedy | 23.8s | 1.000 | 1.00 | 1.000 | 76 | 1,976 |
| 0.5% | SSAKE | 0.07s | 0.989 | 0.99 | 0.032 | 1,778 | 138 |
| 0.5% | Greedy | 27.1s | 0.990 | 1.00 | 0.058 | 701 | 353 |
| 1% | SSAKE | 0.09s | 0.983 | 0.98 | 0.014 | 3,234 | 113 |
| 1% | Greedy | 26.8s | 0.981 | 0.99 | 0.019 | 1,783 | 170 |
| 2% | SSAKE | 0.12s | 0.974 | 0.99 | 0.006 | 5,910 | 100 |
| 2% | Greedy | 25.3s | 0.971 | 0.97 | 0.007 | 4,274 | 112 |

![error](results/meeting_err.png)

### 3.5 D 변화 (오류율 1%)

| D | SSAKE 시간 | SSAKE precision | SSAKE contig | Greedy 시간 | Greedy precision | Greedy contig |
|---|---|---|---|---|---|---|
| 0 | 0.12s | 0.010 | 5,979 | 5.8s | 0.010 | 6,019 |
| 1 | 0.09s | 0.012 | 4,112 | 12.1s | 0.013 | 3,497 |
| 2 | 0.09s | 0.014 | 3,234 | 25.5s | 0.019 | 1,783 |
| 3 | 0.09s | 0.016 | 2,879 | 42.2s | 0.030 | 996 |

![D](results/meeting_D.png)

## 4. 결론

- 오류가 없으면 두 알고리즘의 accuracy, recall, precision, contig 수가 같고 속도만 다릅니다. N=100,000에서 SSAKE는 약 0.04초, Greedy는 약 26초입니다.
- Greedy 시간은 N에 대략 제곱으로 늘어납니다.
- 오류가 있으면 contig가 크게 늘고 precision이 떨어집니다. contig에 남은 오류 염기가 SNP로 호출되기 때문입니다.
- 오류가 있을 때 contig 수는 Greedy가 적습니다. 색인의 정확 일치 조건 때문에 SSAKE가 후보를 놓치는 것으로 추정합니다.
- D를 키우면 두 알고리즘 모두 contig가 줄지만, Greedy는 시간이 늘어납니다.

**한계**: 3.3절의 contig 수를 빼면 seed 1개로 1회 실행했습니다. SSAKE의 0.1초 안팎 시간은 프로세스 시작 시간 수준이라 작은 차이는 의미가 없습니다. repeat, paired-end, 역상보는 이번 기준에서 다루지 않았습니다.

## 5. 시행착오 (이전 C++ 버전, L=50 기준)

아래 값은 `src/`의 C++ 버전으로 얻었고 `results/step0.csv` ~ `step6.csv`에 있습니다.

- **다수결 연장**: 겹치는 read가 다음 글자를 투표하게 했지만 오류율 1%에서 contig 4,844 → 4,705로 거의 효과가 없었습니다. 대부분 후보를 못 찾아 연장이 끝났기 때문입니다. C 버전에서는 뺐습니다.
- **평가기 anchor 길이**: k=14에서는 우연한 일치 때문에 오조립 8,157건이 잘못 잡혔습니다. k=24로 늘려 42건이 됐습니다 (`results/eval_k_check.csv`).
- **repeat**: read 길이 이상(50 이상)의 repeat 20개를 넣으면 오조립이 생겼습니다.
- **규모**: 2-bit 압축을 쓴 C++ 버전은 N=10^8(M=2×10^7)을 73초, 987MB로 처리했습니다. C 버전은 압축을 빼서 이 수치가 적용되지 않습니다.

## 6. 실행 방법

필요: gcc, Python 3, `psutil`, `matplotlib`

```
pip install psutil matplotlib
python -u scripts/run_followup.py
python scripts/plot_followup.py
```

`run_followup.py`가 `c/`를 `build/c/`에 빌드하고 `data/`에 입력을 만듭니다. 약 6분 걸립니다.

조립기를 직접 실행할 때:

```
gcc -O2 -std=c11 c/ssake.c -o build/c/ssake.exe
build/c/ssake.exe --reads reads.txt --o 50 --D 2 --out contigs.fa
```

## 7. 저장소 구성

| 경로 | 내용 |
|---|---|
| `c/` | 현재 구현: 생성기 2개, 조립기 2개, 평가기 |
| `scripts/` | 실험·그래프 스크립트. `run_experiments.py`, `plot.py`는 L=50 단계 0~6용 |
| `results/` | 결과 CSV와 그래프 |
| `src/`, `tests/` | 이전 C++ 버전과 단위 테스트 (더 이상 사용하지 않음) |
| `docs/` | 설계 당시 계획 문서 |

## 8. 남은 일

- 생성기·평가기를 팀에 공유한 뒤 실험 조건과 평가지표 확정
- 벤치마크 "Sliding 방식"의 정의 확인

## 참고

- Warren et al., SSAKE, Bioinformatics, 2007 (원문 확인 필요)
