# DRC Hodoscope Geant4

**기본 시뮬레이션은 Run 16240입니다.** `main`을 받아 최상위 CMake를 빌드하면 진공 월드(`G4_Galactic`)를 사용하는 `hodoscope-run16240`이 생성됩니다.

## 처음 실행하기

```bash
git clone https://github.com/cmirea1234/DRC-Hodoscope-geant4.git
cd DRC-Hodoscope-geant4
```

[설치 안내](docs/INSTALL_KO.md)에 따라 패치를 적용한 Geant4 11.4.1과 Python 가상환경을 준비하고, 계산 노드에서 아래 명령을 실행합니다.

```bash
source build-env.sh
source .venv/bin/activate
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2

python3 scripts/run_run16240.py --binary build/hodoscope-run16240 \
  --source-model uniform_source_plane --source-half-mm 140 \
  --seed 261201109 --target 5 --output runs/run16240-smoke
python3 scripts/validate_run16240_root.py runs/run16240-smoke \
  --channel-map build/run16240-src/RUN16240_CHANNEL_MAP.json
```

검증기는 ROOT의 양쪽 트리거 수와 채널 응답을 확인합니다. 실제 월드 재료는 `runs/run16240-smoke/run.log`의 `RUN16240_WORLD material=G4_Galactic rindex_2p70eV=1`에서 확인할 수 있습니다. 같은 명령을 다시 실행할 때는 새 출력 디렉터리를 지정합니다.

기본 실행은 전자 잡음 0, 소프트웨어 문턱 80 ADC를 사용합니다. 실험 보정을 적용할 때는 `--calibration-dir`에 보유한 채널별 보정표 두 개의 디렉터리를 지정합니다. 검출기 배치, 보정 실행 명령과 별도 원형 PMT 광학 모델은 [Run 16240 실행 안내](docs/RUN16240_SIMULATION_KO.md)에 정리했습니다.

## 이전 결과 재현

`original`은 과거 공기 월드 계산에, `light32`는 광학 전달 비교에 쓰인 모델입니다. 해당 결과를 재현할 때만 `cmake --build build --target hodoscope-original` 또는 `hodoscope-light32` 타깃을 명시합니다. Run 16240의 소스 생성기도 `models/original/`을 입력으로 사용합니다.

- [기존 모델과 5,000트리거 검증 기록](docs/VALIDATION_KO.md)
- [기존 뮤온 Condor 캠페인 실행·합산](docs/MUON_CAMPAIGNS_KO.md)
- [기존 모듈 배치·회전 설정](configs/README_KO.txt)
