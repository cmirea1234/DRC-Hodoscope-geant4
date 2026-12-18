# DRC Hodoscope Geant4 — Run 16240 최종본 (2026-12-01, 12-18 갱신)

Run 16240 우주선 뮤온 데이터와 비교한 **최종 Geant4 시뮬레이션**과 **분석 방법 코드**만 남긴 저장소다.
실행 코드와 분석 코드만 둔다. 결과 파일(그림·표)은 넣지 않는다. 이전 검증·시험용 파일은 git 이력에 있다.

> ## ⚠ 평면(MID) 대응 — ROOT 출력을 직접 읽기 전에 반드시 읽을 것
>
> Geant4 출력의 평면 이름은 **데이터의 MID와 맞지 않는다.** 분석 코드는 `analysis/run16240/code/simdata.py`의 `MAP` 한 곳에서만 바꿔 끼운다. ROOT 파일을 직접 읽으면 이 변환을 직접 해야 한다.
>
> | 데이터 평면 | 재는 좌표 (논문 이름) | 시뮬레이션 평면 번호 (`plane`) | 빌드 이름 (= 파이버 방향) | 파이버 순서 |
> |---|---|---|---|---|
> | MID3 | x (H1 X) | 1 | H1Y | 그대로 |
> | MID13 | y (H1 Y) | 0 | H1X | **거꾸로** (원형 k → 31 − k) |
> | MID5 | x (H2 X) | 3 | H2Y | 그대로 |
> | MID7 | y (H2 Y) | 2 | H2X | **거꾸로** (사각 k → 28 − k, k < 29) |
>
> - **빌드의 MID 라벨은 틀리다.** 빌드(`scripts/build_run16240_source.py`, `calibration/RUN16240_CHANNEL_MAP.json`의 `planes`)는 평면 0/1/2/3을 MID3/13/5/7이라고 적는다. 이것은 임시값이었다. H1만 바뀐 것이 아니라 H2도 바뀌어 있고, 데이터 MID13·MID7은 파이버 순서가 거꾸로다.
> - **빌드 이름은 파이버 방향이다.** 'H1Y' 평면은 파이버가 y 방향이라 x 좌표를 잰다. 그래서 "MID3 = 빌드 H1Y"와 "MID3 = 논문 H1 X"는 같은 평면이다.
> - **events 트리의 트루스 브랜치는 또 다른 이름을 쓴다.** `mid1/mid9/mid15/mid13_primary_active_core_track_mm`(원본 모델의 Run 15105 라벨)이 시뮬레이션 평면 0/1/2/3 순서다. `h1x/h1y/h2x/h2y_*` 브랜치도 시뮬레이션 평면 0/1/2/3이다. 둘 다 위 표로 바꿔 읽는다.
> - **Geant4 안의 노이즈·문턱은 쓰지 않는다.** MID 라벨 기준으로 붙어 있어서 다른 평면에 들어가 있다. 분석은 잡음 없는 신호와 이득만 읽고, 실제 데이터 노이즈·문턱을 입힌다.
> - **트리거 위치:** 최종 형상은 `--trigger-extend-mm 20`이다. 트리거 길이가 80 mm이고, 중심은 T1이 x = −35 mm, T2가 y = −35 mm다(매크로 기본값은 60 mm, −25 mm). 오프셋의 부호를 +로 바꾸면 트리거가 반대쪽 끝에 놓인다.

## 결론 요약

| 항목 | 값 |
|---|---|
| 데이터 | Run 16240, PMT 선택 트리거 1,344개 |
| 히트 판정 | 적분 샘플 260–399, 채널별 노이즈 Q의 (1 − p) 분위 문턱, p = 0.06% (평면 가짜 히트 약 2%) |
| 1 p.e. | 전하 MID3 2,161 / MID13 2,340 / MID5 2,305 / MID7 2,325 ADC×sample (다크 펄스 직접 측정, 2026-12-02), 펄스 높이 34.2 / 35.5 / 38.1 / 38.4 ADC |
| 유효 광량 f | MID3 0.725, MID13 0.75, MID5 0.50, MID7 0.40 (최종 형상에서 진폭 분포 모양으로 결정. 이전 형상의 0.60 / 0.575 / 0.45 / 0.325는 쓰지 않음) |
| 시뮬레이션 형상 | 트리거 10 × 80 × 5 mm, 파이버 160 mm(100 mm 직선 + 60 mm 직선 fan-out), 파이버 SiPM 쪽 20 mm 이동, 월드 G4_Galactic |
| 데이터 비교 | 파이버를 SiPM 쪽으로 20 mm 옮긴 형상이 가장 잘 맞음(16패턴 χ², 형상마다 f를 다시 맞춰 298 → 58). 동시 검출·모듈 간 조건부 비율의 데이터/시뮬레이션 비 0.87–1.07 |
| 결론 | 남은 차이는 실제 겹침(트리거·파이버 배치)에서 나옴. f를 얻었으므로 다음은 빔테스트 시뮬레이션 |

자세한 값과 근거: [analysis/run16240/README_KO.md](analysis/run16240/README_KO.md).

## 구성

| 경로 | 내용 |
|---|---|
| `models/original/` | Geant4 모델 원본(고정, 직접 수정하지 않음) |
| `scripts/build_run16240_source.py` | 원본 모델에 Run 16240 패치(채널 대응, 파이버 경로·길이, G4_Galactic, 직선 fan-out 등)를 적용해 빌드용 소스를 만든다. 옵션 기본값은 원래 형상 |
| `scripts/run_run16240.py` | 작업 하나 실행(매크로 생성 → Geant4 실행 → 상태 기록). 형상 옵션은 아래 |
| `scripts/run16240_smoke.sh`, `condor/run16240_smoke.sub` | 소스 생성 → 빌드 → H2 코어 경계 검사 → 5트리거 실행과 검증 (Condor) |
| `scripts/run16240_task.sh`, `condor/run16240_campaign.sub` | 빌드된 바이너리로 캠페인 작업 실행 + 검증 (Condor) |
| `scripts/validate_run16240_root.py`, `validate_root.py` | ROOT 출력 검증 |
| `scripts/knu_geant4_build.sh`, `apply_geant4_patches.py`, `patches/`, `condor/knu_geant4_build.sub` | 패치한 Geant4 11.4.1 빌드 |
| `data/runtime/`, `data/run16240/` | SiPM 이득·단일 p.e. 템플릿, Run 16240 채널 노이즈·문턱 |
| `extensions/run16240/channel_map_source_20261112.csv` | 채널 대응 원본 시트 |
| `extensions/run16240/Run16240CoreEntry.hh`, `tests/run16240_core_entry.cc` | H2 코어 진입점 재계산과 모서리 회귀 검사 |
| `analysis/run16240/` | 분석 코드(히트 판정, 1 p.e., f, 시뮬레이션 비교)와 입력 표 |

<a id="knu-condor"></a>
## KNU에서 시뮬레이션 실행

AlmaLinux 9, KNU 공유 파일 시스템, CVMFS, HTCondor를 사용한다. **저장소 루트**에서 [README의 Python 환경](README.md)을 먼저 준비한다. 이미 검증된 캠페인이 있으면 [분석 안내](analysis/run16240/README_KO.md)로 넘어간다. 로그인 노드에서 Geant4를 실행하지 않는다.

### 1. Geant4 준비

원본 소스 압축 파일 `geant4-v11.4.1.tar.gz`를 `build-knu/`에 둔다. 빌드 스크립트가 SHA-256 `99dcf5f9d4f806fb8c4fde85cb2674a42e4ca19833143464ff7efa55c1852140`과 패치 3종을 확인한다. 소스와 설치 파일은 Git에 포함되지 않는다.

```bash
mkdir -p build-knu runs/knu_geant4_build runs/run16240_smoke
# 위 압축 파일을 준비한 뒤 최초 한 번만 제출
condor_submit condor/knu_geant4_build.sub
```

작업 출력에서 `GEANT4_BUILD_COMPLETE`를 확인한 뒤 진행한다. 패치한 설치가 이미 있으면 `build-knu/geant4-11.4.1-patched`에 그 디렉터리를 연결해 사용할 수 있다. 기존 설치를 덮어쓰지 않는다.

```bash
source scripts/knu_env.sh
.venv/bin/python scripts/check_runtime.py --patch-record "$knu_g4/applied_patches.json"
```

### 2. 실행 파일 빌드와 경계·5트리거 검사

```bash
mkdir -p runs/run16240_smoke
condor_submit condor/run16240_smoke.sub
```

`runs/run16240_smoke/job_*/workflow.log`에서 먼저 `RUN16240_CORE_ENTRY_PASS`, 마지막에 `RUN16240_SMOKE_PASS`를 확인한다. 이 작업이 `scripts/build_run16240_source.py`로 전용 소스를 만든 뒤 빌드한다. 루트의 `CMakeLists.txt`는 원본 모델용이다.

#### H2 코어 모서리 검사

기존 20 mm 캠페인의 작업 58(시드 `261958522`)에서 `H2XFanoutCoreSolid_28`의 삼각형 모서리 밖에 있는 점을 진입점으로 판정해 `GeomNav1001` 경고가 발생했다. 새 빌드는 양의 유한 진입 거리에서 교점이 `kOutside`일 때만 원래 면을 다시 검사한다. 문제 광선은 인접한 옆면으로 진입하며 거리는 약 0.01642084171 mm다. CTest는 이 광선과 모서리를 빗나가는 광선, 정상 입사를 검사한다.

기존 Geant4 설치를 그대로 쓰고 위 절차로 **실행 파일을 다시 빌드**한다. 원본 형상, 50 pm 표면 허용오차와 경고에 대한 실패 기준은 유지한다. 재계산한 경우 `run.log`에 `RUN16240_CORE_ENTRY`가 남는다. 논문 재현에는 당시 검증을 통과한 99개 작업(4,950개 트리거)만 사용한다. 재실행은 별도 캠페인에 보관한다.

### 3. 최종 형상 캠페인

`BUILD`에는 방금 통과한 job 폴더의 **절대 경로**를 넣는다. 매번 새 캠페인 이름을 사용한다. 경로에는 공백을 넣지 않는다. 로그 폴더를 먼저 만든 뒤 모의 제출로 100개 작업과 인자를 확인한다.

```bash
BUILD="$PWD/runs/run16240_smoke/job_여기에_실제_폴더명"
CAMPAIGN="$PWD/runs/run16240_fibre_shift20_$(date +%Y%m%d_%H%M%S)"
test -x "$BUILD/build/hodoscope-run16240" && test -r "$BUILD/src/RUN16240_CHANNEL_MAP.json" &&
  mkdir "$CAMPAIGN" &&
  condor_submit -dry-run "$CAMPAIGN/preview.ad" CAMPAIGN="$CAMPAIGN" BUILD="$BUILD" condor/run16240_campaign.sub
```

검토 후 같은 셸에서 아래 명령으로 제출한다. 한 작업당 T1·T2 동시 트리거 50개를 요청한다. 새 캠페인은 난수 시드와 검증 통과 수에 따라 논문 표본과 수치가 달라질 수 있다.

```bash
condor_submit CAMPAIGN="$CAMPAIGN" BUILD="$BUILD" condor/run16240_campaign.sub
# 캠페인이 끝난 뒤 이 이름을 분석에 사용
export RUN16240_CAMPAIGNS="$(basename "$CAMPAIGN")"
```

`run16240_campaign.sub`가 전달하는 최종 형상 옵션은 다음과 같다.

```text
--source-model uniform_source_plane --trigger-extend-mm 20 --source-half-mm 170
--h1-bend-from-far-end-mm 100 --h2-bend-from-far-end-mm 100 --fanout-length-mm 60
--world-galactic --straight-fanout --fibre-shift-mm 20
```

| 옵션 | 뜻 |
|---|---|
| `--trigger-extend-mm 20` | 트리거 바 60 → 80 mm (PMT 쪽으로 연장, 교차 영역 고정) |
| `--h1/h2-bend-from-far-end-mm 100`, `--fanout-length-mm 60` | 파이버 160 mm: 먼 쪽 끝에서 100 mm 직선 후 60 mm fan-out |
| `--straight-fanout` | fan-out을 SiPM 간격(4 mm)까지 직선으로 고르게 벌림 |
| `--world-galactic` | 월드 물질 G4_Galactic |
| `--fibre-shift-mm d` | 파이버 전체를 SiPM 쪽으로 d mm 이동(먼 쪽 끝 40 − d mm), 0 < d < 40 |

다음은 [분석 입력 검사와 실행](analysis/run16240/README_KO.md)을 따른다.
