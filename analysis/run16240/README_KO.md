# Run 16240 분석 코드

Run 16240 우주선 데이터로 히트 판정, 1 p.e., 유효 광량 f를 정하고 Geant4 시뮬레이션과 비교하는 코드다.
파일 이름 앞 숫자는 작업 기록의 단계 번호다. 원시 데이터(DRS Wave)와 결과 파일은 저장소에 없고, 실행하면 `results/`에 만들어진다.

경로는 `code/config.py`에서 정한다(환경 변수로 변경): `RUN16240_DIR`(원시 데이터·이전 입력, 기본 `/u/user/chjoung/Run_16240`), `RUN16240_WAVE`(Wave 폴더), `DRC_REPO`(이 저장소; Geant4 출력 `runs/`).
입력 표 `calibration/`: `channel_map.csv`·`RUN16240_CHANNEL_MAP.json`(채널 대응), `pmt_selected_events.csv`(PMT 선택 트리거 1,344개).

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
| **유효 광량 f** | `17_light_yield_f.py` | 시뮬 p.e.를 Binomial(N, f)로 솎아 클러스터 전하 분포 모양(KS)이 데이터와 가장 맞는 f | MID3/13/5/7 = 0.60 / 0.575 / 0.45 / 0.325 |
| 형상 비교 | `56_full_straight.py` | 최종 형상(트리거 80 mm, 파이버 160 mm 직선 fan-out, G4_Galactic) 대 데이터 | |
| 형상 비교 | `59_fibre_shift.py` | 파이버를 SiPM 쪽으로 0/10/20/25/30 mm 이동한 캠페인 비교 | χ² 최소 20 mm |

- 평면 히트 = 사용 채널 하나 이상이 문턱 통과. 제외: MID3 CH1·21·22·23·29, H2 무파이버 DAQ CH7·15·20.
- Geant4 빌드의 MID 라벨(H1X = MID3 등)은 임시값이라 틀리다. 분석은 14단계 대응을 쓴다(`simdata.MAP`: 데이터 MID3/13/5/7 ← 시뮬 평면 1/0/3/2, MID13·MID7 거울 대칭).
- f는 노화·광학 결합·PDE·이득 차이를 묶은 유효값이다.

## 실행

```
cd analysis/run16240
source code/setup_env.sh                       # CVMFS LCG_108: numpy, scipy, matplotlib, uproot
PYTHONPATH=code python3 code/62_spe_charge.py   # 1 p.e. 전하
PYTHONPATH=code python3 code/12_per_channel_threshold.py
PYTHONPATH=code python3 code/17_light_yield_f.py
PYTHONPATH=code python3 code/59_fibre_shift.py  # runs/ 아래 시뮬레이션 캠페인 필요
```
순서: 01 → 04 → 15 → 62 → 12 → 14 → 16 → 17 → 56 → 59. 1·4·14단계는 서버의 이전 입력(`RUN16240_DIR` 아래)도 읽는다.
