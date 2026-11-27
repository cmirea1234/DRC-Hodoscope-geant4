# 처음 설치하고 Run 16240을 실행하기

이 안내는 Linux x86_64 기준입니다. 검증 환경은 AlmaLinux 9, GCC 11.3.0, CMake 3.30.6, Python 3.9.25, **Geant4 11.4.1 + 프로젝트 패치 3종**입니다. 다른 환경은 첫 시험부터 다시 확인합니다.

KNU 로그인 노드에서는 코드 받기·설정·환경 확인·제출만 합니다. 아래 Geant4/프로그램 **컴파일과 시뮬레이션은 계산 자원을 할당받은 노드에서** 실행합니다. 현재 작업 폴더에 이미 설치된 환경을 쓰는 경우에는 2절을 반복하지 말고 환경 파일을 준비한 뒤 3절을 거쳐 4절 또는 5절로 갑니다.

## 1. 코드와 Python 준비

```bash
git clone https://github.com/cmirea1234/DRC-Hodoscope-geant4.git
cd DRC-Hodoscope-geant4
python3 scripts/verify_bundle.py
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements-analysis-tested.txt
```

공백 없는 저장소 경로를 사용합니다. `requirements-analysis-tested.txt`는 검증한 직접 의존성 NumPy 2.0.2/uproot 5.6.9를 고정합니다. Python 3.9.25에서 검증했으며 모든 최신 Python에서 설치된다는 뜻은 아닙니다. 기존 `requirements-analysis.txt`는 허용 범위이고, 설치 시점마다 같은 버전을 고정하지는 않습니다.

컴파일러·CMake·Python/venv·Git·patch·tar가 필요합니다. KNU에서는 CVMFS GCC 11.3.0/CMake 3.30.6을 사용했습니다. 계정별 환경 모듈을 사용해도 되지만 Geant4와 프로그램을 호환되는 컴파일러/ABI로 빌드해야 합니다. `g++ --version`, `cmake --version`, `python3 --version`으로 실제 버전을 확인합니다.

## 2. 패치된 Geant4 준비 — 처음 설치할 때만

[공식 11.4.1 릴리스](https://geant4.web.cern.ch/news/2026-03-13-patch1141) 소스를 사용합니다. 이 저장소는 현재 최신 Geant4가 아니라 **검증한 11.4.1**에 고정돼 있습니다. 같은 버전 번호의 공용 설치본이라도 프로젝트 패치가 없으면 동일한 검증 환경이 아닙니다.

저장소 최상위에서 전용 소스/빌드/설치 디렉터리를 만듭니다. 공용 Geant4 설치에 패치를 덮어쓰지 않습니다.

```bash
mkdir -p build-deps
git clone --depth 1 --branch v11.4.1 https://gitlab.cern.ch/geant4/geant4.git build-deps/geant4-src

# 세 파일의 원본 해시와 패치 적용 가능 여부 확인
python3 scripts/apply_geant4_patches.py --source build-deps/geant4-src
# 확인한 전용 소스 사본에 적용
python3 scripts/apply_geant4_patches.py --source build-deps/geant4-src --apply
```

도구는 세 파일의 해시를 먼저 확인하고, 알 수 없는 버전이면 적용 전에 중단합니다. 적용 후 해시도 검사합니다. 세 패치는 G4UIparsing.cc, G4Voxelizer.cc, G4SurfBits.icc 수정이며 [manifest](../patches/manifest.json)가 원본/수정 해시를 정의합니다.

아래는 **계산 노드에서**, 할당 CPU가 2개 이상일 때의 빌드 예입니다. 컴파일러/CMake 환경을 먼저 설정합니다.

```bash
export G4PREFIX="$PWD/build-deps/geant4-install"
cmake -S build-deps/geant4-src -B build-deps/geant4-build \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=17 \
  -DCMAKE_INSTALL_PREFIX="$G4PREFIX" \
  -DGEANT4_BUILD_MULTITHREADED=OFF \
  -DGEANT4_USE_SYSTEM_EXPAT=OFF -DGEANT4_USE_SYSTEM_CLHEP=OFF \
  -DGEANT4_USE_SYSTEM_ZLIB=OFF -DGEANT4_USE_GDML=OFF \
  -DGEANT4_USE_HDF5=OFF -DGEANT4_USE_QT=OFF \
  -DGEANT4_USE_OPENGL_X11=OFF -DGEANT4_USE_RAYTRACER_X11=OFF \
  -DGEANT4_INSTALL_EXAMPLES=OFF -DGEANT4_INSTALL_DATA=ON
cmake --build build-deps/geant4-build -j2
cmake --install build-deps/geant4-build
cp build-deps/geant4-src/applied_patches.json "$G4PREFIX/applied_patches.json"
source "$G4PREFIX/bin/geant4.sh"
geant4-config --version
geant4-config --check-datasets
```

`GEANT4_INSTALL_DATA=ON`은 빌드에 필요한 데이터셋을 내려받아 설치하므로 네트워크/저장 공간이 필요합니다. 계산 노드에서 외부 다운로드가 안 된다면 데이터셋을 사전에 준비해야 합니다. KNU 검증에서는 `GEANT4_INSTALL_DATA=OFF`와 `GEANT4_INSTALL_DATADIR`로 공유 데이터셋 경로를 지정했습니다. 이 선택은 해당 경로에 아래 데이터가 실제로 존재하는 경우에만 사용합니다. [공식 빌드 옵션 안내](https://geant4.web.cern.ch/documentation/dev/ig_html/InstallationGuide/installguide.html)

검증한 데이터셋은 G4NDL 4.7.1, G4EMLOW 8.8, PhotonEvaporation 6.1.2, RadioactiveDecay 6.1.2, G4PARTICLEXS 4.2, G4PII 1.3, RealSurface 2.2, G4SAIDDATA 2.0, G4ABLA 3.3, G4INCL 1.3, G4ENSDFSTATE 3.0, G4CHANNELING 2.0입니다. `--check-datasets`에서 12종 모두 INSTALLED여야 합니다.

## 3. 환경 파일과 실행 전 검사

저장소의 `build-env.sh`에 **자신의 절대 경로**를 넣습니다. 이름이 `build*`이므로 Git에 포함되지 않습니다. 아래 `/절대경로/...`는 실제 설치 위치로 교체해야 합니다.

```bash
# build-env.sh 내용 예: 먼저 이 설치를 빌드한 컴파일러/CMake를 활성화
# source /자신의/컴파일러/setup.sh
export G4PREFIX=/절대경로/DRC-Hodoscope-geant4/build-deps/geant4-install
source "$G4PREFIX/bin/geant4.sh"
export Geant4_DIR="$G4PREFIX/lib/cmake/Geant4"
if [[ ! -f "$Geant4_DIR/Geant4Config.cmake" ]]; then
  export Geant4_DIR="$G4PREFIX/lib64/cmake/Geant4"
fi
```

KNU 검증에서는 CVMFS 제공 GCC 11.3.0/CMake 3.30.6을 사용했습니다. 자신의 사이트가 제공하는 컴파일러 setup 또는 module 명령을 환경 파일 앞부분에 넣으세요. 사이트별 설치 경로는 관리자 안내를 사용합니다.

Geant4 설치를 만든 컴파일러 설정과 이 실행 환경을 맞춥니다. 새 셸/계산 노드에서도 환경 파일을 읽어야 합니다. [공식 설치 후 환경 설정](https://geant4.web.cern.ch/documentation/dev/ig_html/InstallationGuide/postinstall.html)

```bash
source ./build-env.sh
unset PYTHONPATH PYTHONHOME CPLUS_INCLUDE_PATH C_INCLUDE_PATH
export PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python scripts/check_runtime.py --patch-record "$G4PREFIX/applied_patches.json"
```

`ENVIRONMENT_PASS`는 버전, 패치 이력, 데이터셋, 분석 의존성 확인입니다. 라이브러리 자체가 해당 소스로 빌드됐다는 암호학적 증명이나 물리 검증은 아닙니다. 패치 이력은 위에서 실제 빌드한 설치에만 복사합니다.

## 4. 할당된 계산 노드에서 Run 16240 첫 실행

저장소 루트에서 3절의 환경을 불러온 뒤 기본 타깃을 빌드합니다. 실행기는 새 출력 디렉터리를 만들며, `--target 5`는 T1과 T2가 모두 반응한 사건 5개를 뜻합니다.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$G4PREFIX" -DPython3_EXECUTABLE="$PWD/.venv/bin/python"
cmake --build build -j2
ctest --test-dir build --output-on-failure
.venv/bin/python scripts/run_run16240.py --binary build/hodoscope-run16240 \
  --source-model uniform_source_plane --source-half-mm 140 \
  --target 5 --seed 261201109 --output runs/first_run16240
.venv/bin/python scripts/validate_run16240_root.py runs/first_run16240 \
  --channel-map build/run16240-src/RUN16240_CHANNEL_MAP.json
```

`runs/first_run16240/run.log`에서 실제 월드 재료와 굴절률을 표시한 `RUN16240_WORLD material=G4_Galactic rindex_2p70eV=1`을 확인합니다. ROOT 검증을 통과하면 같은 디렉터리의 `VALIDATION.json`에 `PASS`가 기록됩니다. 자신의 보정 입력으로 실행하는 명령은 [Run 16240 실행 안내](RUN16240_SIMULATION_KO.md)에 있습니다.

## 5. KNU에서 Condor로 첫 실행

직접 계산 노드를 할당받는 대신 KNU의 공유 파일시스템에서 빌드와 검증을 한 잡으로 제출할 수도 있습니다. 3절의 `build-env.sh`와 `.venv`를 준비하고 저장소 루트에서 실행합니다.

```bash
mkdir -p runs/run16240_smoke
condor_submit condor/run16240_smoke.sub
```

제출 파일은 AlmaLinux 9, KNU 공유 파일시스템, CPU 2개와 메모리 4 GiB를 요청합니다. 잡은 Run 16240을 새로 빌드하고 시드 261026304로 5트리거를 생성합니다. 성공하면 `runs/run16240_smoke/job_*/workflow.log`에 `RUN16240_SMOKE_PASS`가, 해당 잡의 `run16240_5/VALIDATION.json`에 `PASS`가 기록됩니다.

## 문제가 생기면

| 증상 | 먼저 확인 |
| --- | --- |
| Geant4Config.cmake를 못 찾음 / 버전 불일치 | `G4PREFIX`, `geant4-config --version`, CMAKE_PREFIX_PATH |
| 데이터셋 누락 | `source "$G4PREFIX/bin/geant4.sh"`, `geant4-config --check-datasets` |
| 공유 라이브러리 또는 GLIBCXX 오류 | Geant4/프로그램 컴파일러 호환성과 `ldd 실행파일` |
| 패치 해시 불일치 | 정확한 11.4.1 소스인지 확인. 오류를 무시하거나 manifest를 맞춰 바꾸지 않음 |
| Condor Held | `condor_q 잡번호 -af HoldReason`, 제출 폴더 `.err`/`.out`, `workflow.log` |
| 큐에서 사라짐 | `condor_history 잡번호 -af JobStatus ExitCode`와 결과 PASS 확인 |
