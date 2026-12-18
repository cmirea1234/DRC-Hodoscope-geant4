# Run 16240 분석 코드

Run 16240 우주선 데이터로 히트 판정, 1 p.e., 유효 광량 f를 정하고 Geant4 시뮬레이션과 비교하는 코드다.
파일 이름 앞 숫자는 분석 기록의 단계 번호다. 저장소에는 코드와 보정표가 들어 있다. 원시 파형과 시뮬레이션 출력은 별도로 준비한다.

## 입력과 경로

저장소 루트에서 [Python 설치와 기본 검사](../../README.md)를 먼저 진행한다. 아래 환경 변수는 필요한 것만 설정한다. Condor에 전달할 때는 모든 경로를 공유 파일 시스템의 절대 경로로 지정한다.

| 환경 변수 | 기본값과 용도 |
|---|---|
| `RUN16240_DIR` | `$HOME/Run_16240`. 원시 데이터와 과거 비교 입력의 기준 경로 |
| `RUN16240_WAVE` | `$RUN16240_DIR/data/Run_16240_Wave`. 각 `Run_16240_Wave_MID_<번호>/*.dat` 폴더의 부모 |
| `DRC_REPO` | 이 저장소의 루트. 다른 곳의 시뮬레이션을 읽으려면 그곳의 `runs/` **상위** 경로로 설정 |
| `RUN16240_CAMPAIGNS` | `run16240_fibre_shift20_20261201`. 같은 형상의 캠페인을 여러 개 합칠 때만 이름을 쉼표로 구분 |
| `RUN16240_RESULTS` | 직접 실행 시 `analysis/run16240/results/`. Condor에서는 기본적으로 작업마다 별도 폴더 사용 |
| `RUN16240_F_SUMMARY` | 기본은 결과 폴더의 `17_light_yield_f/summary.json`. 외부 피팅을 쓰면 해당 파일과 같은 폴더의 `f_scan.csv`도 준비 |

데이터 분석은 MID 3·13·5·7의 Wave가 필요하고 39단계 파형 그림은 MID 18도 필요하다. MID마다 65,536바이트 레코드 1,599개를 이벤트 번호 0–1,598 순으로 읽는다. 시뮬레이션은 `$DRC_REPO/runs/<캠페인>/task_*/VALIDATION.json`에서 `status`가 `PASS`인 작업의 `result.root`만 읽는다. 22단계는 첫 통과 작업의 `run.log`와 `run.mac`으로 형상을 복원한다. 논문에 사용한 20 mm 캠페인은 100개 중 99개가 통과해 동시 트리거 4,950개를 제공했다.

입력 표 `calibration/`:
- 채널 대응: `channel_map.csv`, `RUN16240_CHANNEL_MAP.json`. 이 JSON의 `planes`는 Geant4 빌드 라벨이라 데이터와 맞지 않는다. 대응은 [OVERVIEW 맨 위 표](../../OVERVIEW_KO.md)를 따른다.
- 트리거: `pmt_selected_events.csv`(PMT 선택 트리거 1,344개), `trigger_events.csv`(트리거 1,599개의 CH1·CH5 펄스 높이·CFD·페데스탈).
- 문턱 비교용: `thresholds_mu6.65sigma.csv`(이전 기준 μ + 6.65σ, 12단계에서 비교에만 사용), `channel_thresholds_submitted_p0.05.csv`(투고본 문턱 p = 0.05%, 26b단계).

## 코드

| 용도 | 코드 | 하는 일 | 현재 값 |
|---|---|---|---|
| 전하 Q | `01_compute_q_from_raw.py` | Q = Σ(페데스탈 − raw), 페데스탈 raw[1:151] 평균 | |
| 적분 구간 | `04_integration_window.py` | 구간 27가지 비교(같은 가짜율에서 H2 신호 최대) | 샘플 260–399 |
| 히트 문턱 | `12_per_channel_threshold.py` | 채널별 문턱 = 그 채널 노이즈 Q의 (1 − p) 분위, 평면 가짜 히트 약 2%가 되게 p 결정 | p = 0.06%, 중앙값 1.26 p.e. |
| 채널·평면 대응 | `14_channel_order.py` | H1–H2 위치 상관으로 채널 순서·X/Y 확인 | MID3 = H1Y, MID13 = H1X, MID5 = H2Y, MID7 = H2X |
| **1 p.e. 높이** | `15_dark_count_gain.py` | 신호 없는 구간 다크 펄스를 단일 p.e. 템플릿 정합 필터로 재고 "노이즈 + 1 p.e. + 2 p.e." 피팅 | MID3/13/5/7 = 34.2 / 35.5 / 38.1 / 38.4 ADC |
| **1 p.e. 전하** | `62_spe_charge.py` | 고립 다크 펄스를 뮤온과 같은 140샘플 창으로 적분, 평면별 피팅. 채널별은 오차 5–8%라 평면값 사용 | 2,161 / 2,340 / 2,305 / 2,325 ADC×sample (`config.PE_PLANE`) |
| 시뮬레이션 변환 | `simdata.py`, `16_sim_compare.py` | Geant4 잡음 없는 피크 → 1 p.e. 높이·데이터 Q/피크 비로 데이터 Q 단위 + 실제 노이즈 Q 겹침 → 같은 문턱 | |
| **유효 광량 f** | `17_light_yield_f.py` | 시뮬 p.e.를 Binomial(N, f)로 솎아 클러스터 전하 분포 모양(KS)이 데이터와 가장 맞는 f. f는 맞춘 형상에 딸린 값이다 | 최종 형상: MID3/13/5/7 = 0.725 / 0.75 / 0.50 / 0.40 |
| 형상 비교 | `56_full_straight.py` | 이동 0 mm 기준 형상(트리거 80 mm, 파이버 160 mm 직선 fan-out, G4_Galactic) 대 데이터 | |
| 형상 비교 | `59_fibre_shift.py` | 파이버를 SiPM 쪽으로 0/10/20/25/30 mm 이동한 캠페인 비교 | 한 가지 f를 공통 적용. 형상별 f 재피팅은 별도 연구 |

### 논문 수치·그림 (최종 형상, 위 f)

| 코드 | 하는 일 |
|---|---|
| `18_angle.py` | 천정각 분포: 데이터 평면 쌍 중심 위치 차 대 시뮬레이션 (KS) |
| `19_trigger_acceptance.py` | 트리거당 히트 패턴(무반응 / x만 / y만 / 둘 다), 시뮬레이션 무반응 비율 |
| `21_f_scan_and_normal_efficiency.py`, `21b_paper_figure.py` | f 스캔, 수직 입사 효율, 표 2 |
| `22_sim_track_geometry_figure.py` | 시뮬레이션 트랙·형상 그림 |
| `23_paper_figures.py` | 수용도 분류, 천정각 의존성, 수직 입사 효율 대 f, 문턱 스캔(p는 12단계 값) |
| `24_paper_figures_b.py` | 클러스터 전하, 점유율, 진폭–광량 그림, 유효 영역 밖 히트 |
| `26_trigger_quality_vs_hodoscope.py`, `27_trigger_quality_figure.py` | 트리거 PMT(CH1·CH5) 품질별 무반응 비율 |
| `26b_nohit_by_ch1_group.py` | CH1 펄스가 없어 빠진 트리거 241개의 무반응 비율(CH1 ≤ 10 / 10–60 ADC, 투고본·현재 문턱) |
| `39_paper_figures_planes.py` | 23·24단계 그림을 논문 평면 이름(H1 X 등)으로 다시 그림 + 파형 예시 |

- 평면 히트 = 사용 채널 하나 이상이 문턱 통과. 제외: MID3 CH1·21·22·23·29, H2 무파이버 DAQ CH7·15·20.
- 12단계는 반올림 전 문턱으로 통계를 내고, 이후 단계는 기존 논문과 같이 소수점 첫째 자리로 저장한 `channel_thresholds.csv`를 읽는다. Run 16240의 이벤트 721에서 MID5 CH19 판정이 달라지지만 CH23도 히트하므로 평면 판정은 같다. 1,599개 이벤트의 네 평면 판정을 모두 대조했다.
- 11월 16일의 14단계와 11월 17일의 26단계는 투고 당시 문턱(p = 0.05%)으로 재현된다. 현재 두 단계는 12단계에서 다시 구한 문턱(p = 0.06%)을 사용하므로 상관계수와 히트 수가 일부 달라진다.
- 23단계와 39단계의 천정각 구간에 사건이 없으면 해당 백분율을 JSON의 `null`로 기록한다. 39단계의 파형 예시는 가장 가까운 무반응 채널을 함께 표시한다. MID13 CH17 양옆이 모두 무반응이면 논문 예시와 같이 CH18을 표시한다.
- 히트 없음 = 네 평면 모두 평면 히트가 없는 트리거. 데이터와 시뮬레이션에 같은 문턱·사용 채널·정의를 쓴다.
- Geant4 빌드의 MID 라벨(H1X = MID3 등)은 임시값이라 틀리다. 분석은 14단계 대응을 쓴다(`simdata.MAP`: 데이터 MID3/13/5/7 ← 시뮬 평면 1/0/3/2, MID13·MID7 거울 대칭). 빌드 이름은 파이버 방향이고 논문 이름은 재는 좌표라서, 시뮬 'H1Y' 평면 = 데이터 MID3 = 논문 H1 X다.
- f는 노화·광학 결합·PDE·이득 차이를 묶은 유효값이다.

## 실행

저장소 루트에서 사용할 입력을 먼저 검사한다. `--check`는 경로와 파일 크기, 통과 작업 수를 확인하며 ROOT 내용이나 피팅 결과까지 검증하지 않는다.

```bash
export RUN16240_DIR="$HOME/Run_16240"
# 다른 저장소에 runs/가 있는 경우에만 지정한다.
# export DRC_REPO="$HOME/DRC-Hodoscope-geant4"
.venv/bin/python analysis/run16240/code/run_analysis.py --check --data-only
.venv/bin/python analysis/run16240/code/run_analysis.py --check
```

**KNU**에서는 위 검사를 통과한 범위만 Condor로 제출한다. 제출 노드에서 설정한 위 환경 변수를 작업에 전달하며, 실행 환경은 `code/setup_env.sh`의 CVMFS LCG_108이다. 두 명령 중 하나만 선택한다.

```bash
mkdir -p runs/run16240_analysis
# 데이터 4단계만 실행
condor_submit OPTIONS=--data-only condor/run16240_analysis.sub
# 또는 데이터부터 논문 그림까지 17단계 실행
condor_submit condor/run16240_analysis.sub
```

성공하면 `runs/run16240_analysis/analysis.<cluster>.<proc>.out` 마지막에 `RUN16240_ANALYSIS_PASS`가 남는다. 기본 결과 경로는 `runs/run16240_analysis/job_<cluster>_<proc>/`이다. `RUN16240_RESULTS`를 직접 지정할 때는 다른 작업과 겹치지 않는 폴더를 쓴다.

**별도 계산 환경**에서 직접 실행하려면 `.venv/bin/python analysis/run16240/code/run_analysis.py`에 필요한 경우 `--data-only`를 붙인다. 개별 단계를 실행하려면 같은 Python으로 `analysis/run16240/code/<단계 파일>.py`를 실행한다.

- 데이터만 실행하는 순서는 15 → 62 → 12 → 14다. 62단계는 15단계의 이득 결과를 읽는다.
- 전체 실행은 위 단계에 이어 17 → 16 → 18 → 19 → 21 → 21b → 22 → 23 → 24 → 26 → 26b → 27 → 39 순으로 진행한다. 39단계는 23·24단계의 그림을 평면 이름으로 다시 만든다.
- 01·04는 과거 분석 비교용이다. 각각 `RUN16240_DIR` 아래 `results/05_charge_threshold/gaussian_tail_threshold/waveform_decisions.npz`와 `analysis/pmt_trigger_waveform_20261105/overlay_trigger_reference.csv`가 필요하다.
- 56·59는 추가 형상 비교용이다. 56은 `run16240_full_straight_20261130`이 필요하다. 59는 해당 기준 형상과 `run16240_fibre_shift{10,20,25,30}_20261201` 중 통과한 작업이 있는 캠페인을 비교한다. 개요의 형상별 재피팅 χ²는 별도 67·68단계 연구 결과이며 59단계에서 계산하지 않는다.
