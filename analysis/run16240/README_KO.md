# Run 16240 분석 방법 (최종, 2026-12-01; 12-02 1 p.e. 전하 갱신)

> 2026-12-02: 1 p.e. 전하를 다크 펄스로 직접 재서 평면별 값으로 바꾸고(62단계) 12·16·17·56·59단계를 다시 계산했다. 히트율 변화 ≤ 0.2%p, f는 MID13만 0.55 → 0.575, p.e.로 쓴 숫자는 약 30% 작아졌다.

KNU 서버에서 한 분석 중 **지금 결과를 만드는 단계만** 남겼다. 단계 번호는 원래 작업 기록 번호다(빠진 번호는 대체·배제된 시험).
원시 데이터(DRS Wave)는 저장소에 없다. 경로는 `code/config.py`에서 정하고 환경 변수로 바꿀 수 있다:
`RUN16240_DIR`(원시 데이터·이전 입력, 기본 `/u/user/chjoung/Run_16240`), `RUN16240_WAVE`(Wave 폴더), `DRC_REPO`(이 저장소, 기본은 자동; Geant4 출력 `runs/`가 있는 곳).

## 1. 데이터 → 히트

| 단계 | 코드 | 정한 것 | 값 |
|---|---|---|---|
| 1 | `01_compute_q_from_raw.py` | Q = Σ(페데스탈 − raw), 페데스탈 raw[1:151] 평균 | — |
| 4 | `04_integration_window.py` | 적분 구간(27가지 비교, 같은 가짜율에서 H2 신호 최대) | 샘플 260–399 |
| 62 | `62_spe_charge.py`, `calibration/pe_charge_per_plane.csv` | 1 p.e. 전하: 고립 다크 펄스를 뮤온과 같은 140샘플 창으로 적분, 평면별 "노이즈 + 1 p.e. + 2 p.e." 피팅 (채널별은 오차 5–8%라 평면값 사용, `results/62_spe_charge/channel_note_KO.md`) | MID3 2,161, MID13 2,340, MID5 2,305, MID7 2,325 ADC×sample (`config.PE_PLANE`). 이전 1,628(= 1,770 × 0.92, `calibration/pe_scale.csv`)은 확인 안 된 상속값이라 대체 |
| 12 | `12_per_channel_threshold.py`, `12b_noise_window_check.py` | 채널별 문턱 = 그 채널 노이즈 Q(구간 560–699, 700–839, 840–979, 입자 섞인 사건 제거)의 (1 − p) 분위, p = 0.06% 공통 | 중앙값 1.26 p.e., 평면 가짜 히트 1.5–2.2% |
| 14 | `14_channel_order.py` | 채널 순서·평면 대응(H1–H2 위치 상관) | MID3 = H1Y, MID13 = H1X, MID5 = H2Y, MID7 = H2X |

- 평면 대응 주의: Geant4 빌드의 MID 라벨(H1X = MID3, H1Y = MID13, H2X = MID5, H2Y = MID7)은 임시값이라 틀리다. 분석은 14단계 대응을 쓴다(`simdata.py` `MAP`: 데이터 MID3/13/5/7 ← 시뮬레이션 평면 1/0/3/2, MID13·MID7 거울 대칭).
- 평면 히트 = 사용 채널 하나 이상이 문턱 통과. 제외: MID3 CH1·21·22·23·29(다크카운트 거의 없음), H2 무파이버 DAQ CH7·15·20.
- 분모: PMT 선택 트리거 1,344개(`calibration/pmt_selected_events.csv`의 `PMT_selected`).
- 데이터 결과(트리거당 %): none 32.2, H1 8.6, H2 16.7, 네 면 5.5, MID3/13/5/7 = 23.0/25.1/47.8/31.8 (`results/12_per_channel_threshold/summary.json`).

## 2. p.e.와 유효 광량 f

| 단계 | 코드 | 정한 것 | 값 |
|---|---|---|---|
| 15 | `15_dark_count_gain.py` | 신호 없는 구간(600–979) 다크 펄스를 단일 p.e. 템플릿 정합 필터로 재고, 노이즈 꼬리 + 1·2 p.e. 가우스로 피팅 | MID3 34.2 ± 1.3, MID13 35.5 ± 1.7, MID5 38.1 ± 0.9, MID7 38.4 ± 0.8 ADC |
| 61 | `61_spe_template_timescale.py` | 템플릿 시간 축 점검: 샘플 단위로 0.2 ns/샘플 펼침이 실제 펄스와 맞음(최적 0.16–0.18). 0.667로 펼치면 봉우리 없음 | 15단계 유지 |
| 16 | `16_sim_compare.py`, `simdata.py` | 시뮬레이션 → 데이터 Q: 잡음 없는 피크 / 시뮬 gain × 15단계 1 p.e. 높이 × 데이터 Q/피크 비(77–80) + 실제 노이즈 Q 20회 겹침, 문턱은 12단계 | — |
| 17 | `17_light_yield_f.py` | 시뮬 p.e.를 Binomial(N, f)로 솎아 클러스터 전하 분포 모양(KS)이 데이터와 가장 맞는 f. 같은 모듈 두 면 모두 맞은 사건만, 비율 정보는 안 씀 | MID3 0.60, MID13 0.575, MID5 0.45, MID7 0.325 |

그림: `results/15_dark_count_gain/spe_amplitude_MID*.png`, `results/17_light_yield_f/amplitude_data_vs_sim.png`, 채널별 문턱 `results/12_per_channel_threshold/intADC_threshold_MID*.pdf`.
f는 노화·광학 결합·PDE·이득 차이를 묶은 유효값이다.

## 3. 시뮬레이션과 비교 (형상)

`simdata.CAMPAIGNS`에 캠페인 이름(저장소 `runs/` 아래)을 넣어 같은 방법으로 비교한다.

| 단계 | 코드 | 내용 |
|---|---|---|
| 56 | `56_full_straight.py` | 최종 형상(트리거 80 mm, 파이버 160 mm 직선 fan-out, G4_Galactic) 대 데이터 |
| 58 | `58_hits_by_active_crossing.py` | 면별 반응을 활성 영역 통과 여부로 나눔: 트리거 75%가 활성 영역을 안 지나고, 차이는 여기서 생김 |
| 59 | `59_fibre_shift.py`, `59b_slide_table.py` | 파이버 전체를 SiPM 쪽으로 0/10/20/25/30 mm 이동 (표 생성은 59b) |

59단계 결과(트리거당 %, `results/59_fibre_shift/slide_table_all_shifts.csv`):

| | 0 | 10 | 20 | 25 | 30 | 데이터 |
|---|---:|---:|---:|---:|---:|---:|
| none | 24.4 | 24.7 | 28.1 | 29.2 | 30.9 | 32.2 ± 1.3 |
| H1 | 10.2 | 10.7 | 9.8 | 9.2 | 9.5 | 8.6 ± 0.8 |
| H2 | 14.5 | 15.3 | 14.8 | 13.7 | 13.9 | 16.7 ± 1.0 |
| MID3 | 27.0 | 26.6 | 26.1 | 23.0 | 18.9 | 23.0 ± 1.1 |
| MID13 | 37.8 | 33.6 | 26.3 | 21.2 | 18.2 | 25.1 ± 1.2 |
| MID5 | 54.6 | 55.9 | 54.3 | 54.9 | 53.8 | 47.8 ± 1.4 |
| MID7 | 26.9 | 27.3 | 27.2 | 25.8 | 26.0 | 31.8 ± 1.3 |
| 16패턴 χ² (자유도 15) | 317 | 165 | 69 | 106 | 201 | |

결론: 시뮬레이션에 반영되지 않은 것은 실제 겹침(트리거·파이버 배치)이고, 이를 바꾸면 결과가 그에 따라 데이터 쪽으로 움직인다. H2 면별 차이(MID5 +5%p, MID7 −6%p)는 남지만 더 맞추지 않는다. 유효 광량 f를 얻었으므로 빔테스트 시뮬레이션으로 넘어간다.
형상 그림: `results/geometry/compare_{top,side}_straight.png`(왼쪽 이전, 오른쪽 최종).

## 4. 실행

```
cd analysis/run16240
source code/setup_env.sh                              # CVMFS LCG_108: numpy, scipy, matplotlib, uproot
PYTHONPATH=code python3 code/12_per_channel_threshold.py
PYTHONPATH=code python3 code/59_fibre_shift.py         # runs/ 아래 캠페인 필요
```
- 1·4·14단계는 서버의 이전 입력(`RUN16240_DIR` 아래 `results/`, `analysis/`)도 읽는다.
- 확인: 저장소 사본으로 56단계를 다시 돌려 서버 결과와 같은 `summary.json`을 얻었다.
