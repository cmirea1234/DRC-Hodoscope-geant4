# DRC Hodoscope Geant4 — Run 16240 최종본 (2026-12-01, 12-02 갱신)

Run 16240 우주선 뮤온 데이터와 비교한 **최종 Geant4 시뮬레이션**과 **분석 방법 코드**만 남긴 저장소다.
이전 검증·시험용 파일(KNU 초기 검증, 빔 시험 예제, 배치 시험, light32 실행 등)은 정리했다. 필요하면 git 이력(이 커밋 이전)에서 찾는다.

## 결론 요약

| 항목 | 값 |
|---|---|
| 데이터 | Run 16240, PMT 선택 트리거 1,344개 |
| 히트 판정 | 적분 샘플 260–399, 채널별 노이즈 Q의 (1 − p) 분위 문턱, p = 0.06% (평면 가짜 히트 약 2%) |
| 1 p.e. | 전하 MID3 2,161 / MID13 2,340 / MID5 2,305 / MID7 2,325 ADC×sample (다크 펄스 직접 측정, 2026-12-02), 펄스 높이 34.2 / 35.5 / 38.1 / 38.4 ADC |
| 유효 광량 f | MID3 0.60, MID13 0.575, MID5 0.45, MID7 0.325 (진폭 분포 모양으로 결정) |
| 시뮬레이션 형상 | 트리거 10 × 80 × 5 mm, 파이버 160 mm(100 mm 직선 + 60 mm 직선 fan-out), 월드 G4_Galactic |
| 데이터 비교 | 파이버를 SiPM 쪽으로 20–25 mm 옮기면 무반응·H1 비율이 데이터와 맞음(16패턴 χ² 317 → 69) |
| 결론 | 남은 차이는 실제 겹침(트리거·파이버 배치)에서 나옴. f를 얻었으므로 다음은 빔테스트 시뮬레이션 |

자세한 값과 근거: [analysis/run16240/README_KO.md](analysis/run16240/README_KO.md).

### 평면(MID) 대응 — 주의

| | H1X | H1Y | H2X | H2Y |
|---|---|---|---|---|
| **실제(데이터로 확인, 분석에서 사용)** | **MID13** | **MID3** | **MID7** | **MID5** |
| Geant4 빌드 라벨(임시, 틀림) | MID3 | MID13 | MID5 | MID7 |
| `models/original` 원본 라벨(Run 15105) | MID1 | MID9 | MID15 | MID13 |

- Geant4 출력은 그대로 두고 분석에서 바꿔 끼운다: 데이터 MID3/13/5/7 ← 시뮬레이션 평면 1/0/3/2, MID13·MID7은 평면 중심 기준 거울 대칭 (`analysis/run16240/code/simdata.py`의 `MAP`).
- 그래서 Geant4 안의 노이즈·문턱(MID 기준)은 다른 평면에 붙어 있지만 쓰지 않는다. 분석은 시뮬레이션의 잡음 없는 신호와 이득만 읽고 실제 데이터 노이즈·문턱을 입힌다. 결과(f, 히트율, 59단계 표)는 실제 대응 기준이다.

## 구성

| 경로 | 내용 |
|---|---|
| `models/original/` | Geant4 모델 원본(고정, 직접 수정하지 않음). `models/light32/`, `macros/light32.mac`는 무결성 검사(`scripts/verify_bundle.py`)가 함께 확인하므로 남김 |
| `scripts/build_run16240_source.py` | 원본 모델에 Run 16240 패치(채널 대응, 파이버 경로·길이, G4_Galactic, 직선 fan-out 등)를 적용해 빌드용 소스를 만든다. 옵션 기본값은 원래 형상 |
| `scripts/run_run16240.py` | 작업 하나 실행(매크로 생성 → Geant4 실행 → 상태 기록). 형상 옵션은 아래 |
| `scripts/run16240_smoke.sh`, `condor/run16240_smoke.sub` | 소스 생성 → 빌드 → 5트리거 회귀 실행 → 검증 (Condor) |
| `scripts/run16240_task.sh`, `condor/run16240_campaign.sub` | 빌드된 바이너리로 캠페인 작업 실행 + 검증 (Condor) |
| `scripts/validate_run16240_root.py`, `validate_root.py` | ROOT 출력 검증 |
| `scripts/knu_geant4_build.sh`, `apply_geant4_patches.py`, `patches/`, `condor/knu_geant4_build.sub` | 패치한 Geant4 11.4.1 빌드 |
| `data/runtime/`, `data/run16240/` | SiPM 이득·단일 p.e. 템플릿, Run 16240 채널 노이즈·문턱 |
| `extensions/run16240/channel_map_source_20261112.csv` | 채널 대응 원본 시트 |
| `analysis/run16240/` | 분석 방법 코드, 보정값, 결과 요약 |

## 실행 (KNU, Condor 전용 — 로그인 노드에서 Geant4를 돌리지 않는다)

1. Geant4 11.4.1 + 패치 3종을 한 번 빌드: `condor_submit condor/knu_geant4_build.sub` (환경은 `scripts/knu_env.sh`).
2. Python: `python3 -m venv .venv && .venv/bin/python -m pip install -r requirements-analysis-tested.txt`.
3. 빌드·회귀: `condor_submit condor/run16240_smoke.sub` → `runs/run16240_smoke/job_<cluster>_*` (마지막 줄 `RUN16240_SMOKE_PASS`).
4. 캠페인: `condor/run16240_campaign.sub`의 `$(CAMPAIGN)`(출력 폴더), `$(BUILD)`(3번의 job 폴더)를 채워 제출. 최종 형상 옵션:

```
uniform_source_plane --trigger-extend-mm 20 --source-half-mm 170 \
  --h1-bend-from-far-end-mm 100 --h2-bend-from-far-end-mm 100 --fanout-length-mm 60 \
  --world-galactic --straight-fanout [--fibre-shift-mm 20|25]
```

| 옵션 | 뜻 |
|---|---|
| `--trigger-extend-mm 20` | 트리거 바 60 → 80 mm (PMT 쪽으로 연장, 교차 영역 고정) |
| `--h1/h2-bend-from-far-end-mm 100`, `--fanout-length-mm 60` | 파이버 160 mm: 먼 쪽 끝에서 100 mm 직선 후 60 mm fan-out |
| `--straight-fanout` | fan-out을 SiPM 간격(4 mm)까지 직선으로 고르게 벌림 |
| `--world-galactic` | 월드 물질 G4_Galactic |
| `--fibre-shift-mm d` | 파이버 전체를 SiPM 쪽으로 d mm 이동(먼 쪽 끝 40 − d mm), 0 < d < 40 |

5. 분석: [analysis/run16240/README_KO.md](analysis/run16240/README_KO.md).
