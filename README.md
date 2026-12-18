# DRC Hodoscope Geant4 · Run 16240

우주선 뮤온 데이터와 Geant4 시뮬레이션을 비교하는 코드입니다. 이 브랜치는 Run 16240 분석용입니다. 빔테스트는 별도 브랜치 `beamtest/kek2026`에서 관리합니다.

**처음 실행할 때** 저장소 루트에서 아래 명령으로 설치와 기본 검사를 진행하세요. 이 검사는 원시 파형, ROOT 파일, Geant4 설치가 없어도 됩니다.

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements-analysis-tested.txt
.venv/bin/python -m pip check
.venv/bin/python -m unittest discover -s tests -v
```

고정 버전은 KNU의 Python 3.9.25에서 확인했습니다. 다른 Python 버전에는 `requirements-analysis.txt`의 호환 범위를 사용하세요. 기본 검사는 파일 무결성, 빌드용 소스 생성, 평면·채널 변환, 트리거 선택과 작은 예제 ROOT 입력을 확인합니다.

| 하려는 일 | 안내 |
|---|---|
| 데이터와 시뮬레이션의 평면 번호를 대응시키기 | [평면 대응표와 최종 형상](OVERVIEW_KO.md) |
| 기존 Wave와 시뮬레이션을 사용해 분석하기 | [입력 준비, 사전 점검, 논문 그림 재생성](analysis/run16240/README_KO.md) |
| KNU에서 시뮬레이션을 새로 만들기 | [Geant4 빌드, 5트리거 검사, 캠페인 제출](OVERVIEW_KO.md#knu-condor) |

ROOT 파일을 직접 읽을 때는 데이터 MID 3·13·5·7을 시뮬레이션 평면 **1·0·3·2**에 대응시키고 MID 13·7의 순서를 뒤집습니다. `analysis/run16240/code/simdata.py`가 이 변환을 수행합니다.

## 폴더 구성

| 위치 | 역할 |
|---|---|
| `analysis/run16240/code/`, `calibration/` | 단계별 분석 코드와 저장소에 포함된 입력 표 |
| `models/original/`, `macros/`, `patches/` | 원본 모델과 매크로, Geant4 11.4.1 패치 |
| `data/`, `extensions/` | 실행용 보정 자료, 채널 배선 원본과 H2 코어 경계 계산 |
| `scripts/`, `condor/` | 소스 생성, 검증, KNU 제출 스크립트 |
| `tests/` | Python 기본 검사와 Geant4 빌드 시 실행하는 H2 코어 경계 검사 |

원시 Wave, 시뮬레이션 ROOT, Geant4 소스 압축 파일은 별도 입력입니다. `build-knu/`, `runs/`, `analysis/run16240/results/`, `.venv/`는 로컬에서 생성되며 Git에서 제외됩니다. KNU 로그인 노드에서는 사전 검사만 하고 시뮬레이션과 본 분석은 Condor로 제출하세요.
