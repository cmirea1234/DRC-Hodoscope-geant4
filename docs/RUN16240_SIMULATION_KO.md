# Run 16240 시뮬레이션 실행

전체 호도스코프의 `hodoscope-run16240` 실행 파일은 `WorldLV`에 `G4_Galactic`을 할당한다. 진공의 광학 굴절률은 1이다. T1, H1, H2, T2의 수직 기준 좌표는 각각 +80, +20, −20, −75 mm이다. 두께 5 mm인 트리거 섬광체 사이의 안쪽 면 거리는 150 mm이다. 기존 공기 월드에서 생성한 Run 16240 ROOT 결과는 그때의 설정에 해당한다.

## 전체 검출기

[설치 안내](INSTALL_KO.md)에 따라 저장소 패치를 적용한 Geant4 11.4.1과 분석용 Python 환경(NumPy, uproot)을 준비한다. 아래 명령은 저장소 루트에서 실행한다. 생성 소스와 각 계산 결과는 새로운 디렉터리에 쓴다.

```bash
source .venv/bin/activate
python3 scripts/build_run16240_source.py --output build-run16240-src
cmake -S build-run16240-src -B build-run16240 -DCMAKE_BUILD_TYPE=Release
cmake --build build-run16240 -j2
python3 scripts/run_run16240.py --binary build-run16240/hodoscope-run16240 \
  --source-model uniform_source_plane --source-half-mm 140 \
  --seed 261201109 --target 5 --output runs/run16240-smoke
python3 scripts/validate_run16240_root.py runs/run16240-smoke \
  --channel-map build-run16240-src/RUN16240_CHANNEL_MAP.json
```

`run.log`에 `RUN16240_WORLD material=G4_Galactic rindex_2p70eV=1`이 출력된다. 이 값은 실행 중 실제 월드 볼륨에 할당된 재료에서 읽는다.

실험 보정 파일 없이 실행하면 전자 잡음은 0이고 소프트웨어 문턱은 80 ADC이다. 보유한 채널별 보정을 적용하려면 `run16240_channel_noise.csv`와 `run16240_thresholds.csv`가 들어 있는 디렉터리를 `--calibration-dir`로 지정한다. 예를 들어 기존 생산 잡 한 개의 선원 조건과 시드를 쓰는 명령은 다음과 같다.

```bash
python3 scripts/run_run16240.py --binary build-run16240/hodoscope-run16240 \
  --source-model uniform_source_plane --source-half-mm 140 \
  --seed 261201109 --target 50 --calibration-dir /path/to/private/calibration \
  --output runs/run16240-calibrated
```

## PMT 광학 실행

PMT 광학 응답은 별도 TriggerLGStudy 실행 파일에서 계산한다. 직접 결합 구성은 60 × 10 × 5 mm 막대, 0.10 mm 젤, 지름 15 mm 유효 창을 사용하며 석영 두께는 0.29 mm로 가정한다. 전체 호도스코프의 뮤온 선택은 두 트리거 막대의 에너지 침적을 사용한다.

```bash
export EXT="$PWD/extensions/trigger_optics"
git clone https://github.com/Gpilan/TriggerLGStudy.git
cd TriggerLGStudy
git checkout --detach ed1bc13b71a0c48e8d7abead0feb78d49fb129d7
git apply --check "$EXT/run16240.patch"
git apply "$EXT/run16240.patch"
source envset.sh
export TRIGGER_ROOT="$PWD"
cmake -S . -B build
cmake --build build -j2
bash "$EXT/job.sh" -30.245 20 610347 ./window-sample
```

이 실행에는 Geant4 11.4, ROOT와 PyROOT, NumPy 및 Expat 개발 파일이 필요하다. 실행 인수는 입사 위치 y(mm), 뮤온 수, 시드, 새 출력 디렉터리 순서이다. 출력 디렉터리에는 ROOT와 광자 도달 시간 분포를 담은 `map.npz`가 생성된다.
