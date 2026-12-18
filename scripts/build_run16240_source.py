"""Generate the Run 16240 build of the original model without editing the frozen payload.

What changes relative to models/original (and nothing else):
  1. H2 square fibres are routed to the SiPM 4x8 pixel given by the Run 16240
     channel-map sheet.  The legacy route (fibre k -> row k%4, column k/4)
     differs from the sheet for fibres 19..29, whose sheet grid has empty
     pixels at DAQ CH7, CH15 and CH20.  The three non-physical local channels
     29..31 are assigned to those empty pixels so the map stays a bijection.
     H1 round routing already matches the sheet; this script asserts that.
  2. Noise, threshold and gain inputs are keyed by DAQ channel and are
     placed on the fibre wired to that DAQ channel.  The legacy code put DAQ
     channel n's calibration on fibre n.
  3. MID labels are Run 16240's MIDs, but the X/Y assignment written here
     (H1X=MID3, H1Y=MID13, H2X=MID5, H2Y=MID7) is PROVISIONAL and turned out wrong.
     The real assignment from data is MID3=H1Y, MID13=H1X, MID5=H2Y, MID7=H2X
     (MID13/MID7 mirrored); the analysis applies it (analysis/run16240/code/simdata.py MAP).
     The Geant4 labels are kept so the frozen regression output stays identical.
     Calibration files are run16240_channel_noise.csv and run16240_thresholds.csv.
  4. H2 square cores recheck contradictory positive entry distances against
     the original mesh. The geometry and surface tolerance are unchanged.

The internal 'local_channel' stays the fibre index.  The DAQ channel of any
local channel is fanout_row*8+fanout_column (v21_geometry_map tree).
"""
import argparse
import csv
import difflib
import hashlib
import json
import shutil
from pathlib import Path

from verify_bundle import BASE, verify

SHEET = BASE/'extensions/run16240/channel_map_source_20261112.csv'
SHEET_SHA256 = '3625a20bd3dfbf6af05a31ca7c583d4830c20fa8572aade10ea482fc0ffef8bf'
MIDS = (3, 13, 5, 7)


def read_sheet():
    raw = SHEET.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == SHEET_SHA256, 'channel-map sheet changed'
    rows = list(csv.reader(raw.decode().splitlines()))

    def grid(first):
        return [[int(rows[first+y][2+x]) if rows[first+y][2+x].strip() else None
                 for x in range(8)] for y in range(4)]
    assert rows[4][1] == 'square' and rows[13][1] == 'round' and rows[19][1] == 'SiPM channel'
    sipm, square, round_ = grid(19), grid(6), grid(13)
    assert sipm == [[1+8*y+x for x in range(8)] for y in range(4)], 'SiPM grid is not row-major'
    assert sorted(v for r in square for v in r if v) == list(range(1, 30))
    assert sorted(v for r in round_ for v in r if v) == list(range(1, 33))
    return square, round_


def square_daq_of_local(square):
    daq = [None]*32
    empty = []
    for row in range(4):
        for col in range(8):
            fibre = square[row][col]
            if fibre is None:
                empty.append(row*8+col)
            else:
                daq[fibre-1] = row*8+col
    assert empty == [7, 15, 20], empty
    daq[29:32] = empty
    assert sorted(daq) == list(range(32))
    return daq


def check_round(round_):
    # Legacy 2x16_staggered ascending: local k -> slot row k/16, column k%16
    # -> fanout row 2*(k/16)+(k%16)%2, fanout column (k%16)/2.
    for k in range(32):
        r, c = divmod(k, 16)
        assert round_[2*r+c % 2][c//2] == k+1, f'round local {k} disagrees with sheet'


def replace_once(text, old, new):
    assert text.count(old) == 1, f'patch anchor not unique ({text.count(old)}): {old[:80]!r}'
    return text.replace(old, new)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    verify()
    square, round_ = read_sheet()
    check_round(round_)
    sq = square_daq_of_local(square)
    legacy = [(k % 4)*8 + k//4 for k in range(29)]
    moved = [k for k in range(29) if sq[k] != legacy[k]]

    root = a.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    shutil.copytree(BASE/'models/original', root/'models/original')
    patch = []

    def save(path, old, new):
        path.write_text(new)
        patch.extend(difflib.unified_diff(old.splitlines(True), new.splitlines(True),
                     fromfile=str(path.relative_to(root)), tofile=str(path.relative_to(root))))

    # Keep the frozen model and its zero-distance boundary handling intact.
    include = root/'models/original/include'
    helper_file = 'Run16240CoreEntry.hh'
    save(include/helper_file, '', (BASE/'extensions/run16240'/helper_file).read_text())
    core = include/'H2CoreBoundaryTessellatedSolid.hh'
    old = core.read_text()
    s = replace_once(old, '// Only resolves the Geant4 tessellated surface double-zero ambiguity.',
                     '#include "Run16240CoreEntry.hh"')
    s = replace_once(s, 'if(din!=0.)return din;',
                     'if(din!=0.)return run16240::coreEntry(*this,p,v,din);')
    save(core, old, s)

    # ---- DetectorConstruction.cc: sheet routing for H2 square planes ----
    dc = root/'models/original/src/DetectorConstruction.cc'
    old = dc.read_text()
    table = ','.join(map(str, sq))
    helper = f'''namespace run16240 {{
// Generated by scripts/build_run16240_source.py from
// extensions/run16240/channel_map_source_20261112.csv (sha256 {SHEET_SHA256[:16]}...).
// DAQ channel (= SiPM pixel row*8+column, 0-based) of each H2 square local
// channel.  Locals 0..28 are fibres 1..29; 29..31 are the empty pixels.
constexpr G4int kSquareDaqOfLocal[32]={{{table}}};
}}  // namespace run16240

void DetectorConstruction::RequireRun16240SquareContract(G4int plane) const {{
  if(fH2SquareFibreCount==29&&GetPlaneLayout(plane)=="single1x32"&&
     GetPlaneChannelOrder(plane)=="ascending")return;
  G4ExceptionDescription message;
  message<<"Run 16240 square routing requires h2SquareFibreCount 29, "
         <<"single1x32 and ascending order on plane "<<plane;
  G4Exception("DetectorConstruction::RequireRun16240SquareContract",
              "HODO_RUN16240_SQUARE_MAP",FatalException,message);
}}

G4int DetectorConstruction::GetPlaneFanoutRow('''
    s = replace_once(old, 'G4int DetectorConstruction::GetPlaneFanoutRow(', helper)
    s = replace_once(s, '''    G4int plane, G4int channel) const {
  const auto slot = ResolveLayoutSlot(
      GetPlaneLayout(plane), GetPlaneChannelOrder(plane), channel);
  return slot.columns == 32
      ? slot.column%4 : 2*slot.row+slot.column%2;''', '''    G4int plane, G4int channel) const {
  if(plane>=2&&plane<4&&!fH2PhysicalRound) {
    RequireRun16240SquareContract(plane);
    return run16240::kSquareDaqOfLocal[std::clamp(channel,0,31)]/8;
  }
  const auto slot = ResolveLayoutSlot(
      GetPlaneLayout(plane), GetPlaneChannelOrder(plane), channel);
  return slot.columns == 32
      ? slot.column%4 : 2*slot.row+slot.column%2;''')
    # ---- Measured fibre lengths (optional; 0 keeps the original 20 mm exit / 100 mm fan-out) ----
    s = replace_once(s, '''void DetectorConstruction::BuildFanoutPreview(G4LogicalVolume* world) {
  constexpr G4double straightExitLength = 20.*mm;
  constexpr G4double fanoutLength = 100.*mm;''', '''void DetectorConstruction::BuildFanoutPreview(G4LogicalVolume* world) {
  constexpr G4double legacyStraightExitLength = 20.*mm;
  // Run 16240: optional measured lengths (0 = original geometry).
  const G4double fanoutLength =
      fRun16240FanoutLength>0. ? fRun16240FanoutLength : 100.*mm;
  if(!std::isfinite(fRun16240FanoutLength)||fRun16240FanoutLength<0.||
     fRun16240FanoutLength>200.*mm||!std::isfinite(fRun16240BendFromFarEndH1)||
     !std::isfinite(fRun16240BendFromFarEndH2)||fRun16240BendFromFarEndH1<0.||
     fRun16240BendFromFarEndH2<0.)
    G4Exception("DetectorConstruction::BuildFanoutPreview","HODO_RUN16240_LENGTHS",
                FatalException,"Run 16240 fibre lengths must be finite, >=0 and fan-out <=200 mm.");
  G4cout<<"RUN16240_FIBRE_LENGTHS h1_bend_from_far_end_mm="<<fRun16240BendFromFarEndH1/mm
        <<" h2_bend_from_far_end_mm="<<fRun16240BendFromFarEndH2/mm
        <<" fanout_length_mm="<<fanoutLength/mm<<" (0 = original 20 mm straight exit)"<<G4endl;''')
    s = replace_once(s, '''      const auto farEnd=fFibreFarEndExtension>0.
          ? activeBounds[0]-fFibreFarEndExtension : -activeHalfLength;
      centres.push_back(axis == 0
        ? G4ThreeVector(farEnd,sourceTransverse,sourceZ)
        : G4ThreeVector(sourceTransverse,farEnd,sourceZ));''', '''      const auto farEnd=fFibreFarEndExtension>0.
          ? activeBounds[0]-fFibreFarEndExtension : -activeHalfLength;
      const G4double bendFromFarEnd=
          round ? fRun16240BendFromFarEndH1 : fRun16240BendFromFarEndH2;
      const G4double straightExitLength=bendFromFarEnd>0.
          ? farEnd+bendFromFarEnd-activeHalfLength : legacyStraightExitLength;
      if(straightExitLength<1.*mm)
        G4Exception("DetectorConstruction::BuildFanoutPreview","HODO_RUN16240_LENGTHS",
                    FatalException,"Bend must start at least 1 mm after the active straight section.");
      if(channel==0)
        G4cout<<"RUN16240_FIBRE_PATH plane="<<plane<<" far_end_mm="<<farEnd/mm
              <<" bend_start_mm="<<(activeHalfLength+straightExitLength)/mm
              <<" straight_from_far_end_mm="<<(activeHalfLength+straightExitLength-farEnd)/mm
              <<" fanout_axial_mm="<<fanoutLength/mm<<G4endl;
      centres.push_back(axis == 0
        ? G4ThreeVector(farEnd,sourceTransverse,sourceZ)
        : G4ThreeVector(sourceTransverse,farEnd,sourceZ));''')
    s = replace_once(s, '''      .SetStates(G4State_PreInit);
  fMessenger->DeclareProperty("activePlaneOverlap",fActivePlaneOverlap,''', '''      .SetStates(G4State_PreInit);
  fMessenger->DeclarePropertyWithUnit("run16240BendFromFarEndH1","mm",fRun16240BendFromFarEndH1,
      "Run 16240: fibre length from the far (taped) end to the start of the H1 fan-out bend. 0 = original.")
      .SetStates(G4State_PreInit);
  fMessenger->DeclarePropertyWithUnit("run16240BendFromFarEndH2","mm",fRun16240BendFromFarEndH2,
      "Run 16240: fibre length from the far (taped) end to the start of the H2 fan-out bend. 0 = original.")
      .SetStates(G4State_PreInit);
  fMessenger->DeclarePropertyWithUnit("run16240FanoutLength","mm",fRun16240FanoutLength,
      "Run 16240: axial fan-out length from bend start to the SiPM face, all planes. 0 = original 100 mm.")
      .SetStates(G4State_PreInit);
  fMessenger->DeclareProperty("activePlaneOverlap",fActivePlaneOverlap,''')
    # ---- Uniform square-fibre spread (optional; with /hodo/fanoutLinearFanout true gives straight-line fan-out for all planes) ----
    s = replace_once(s, '''                ? std::pow(t,2.)''', '''                ? (fRun16240FanoutUniformSpread ? t : std::pow(t,2.))''')
    s = replace_once(s, '''  fMessenger->DeclarePropertyWithUnit("run16240FanoutLength","mm",fRun16240FanoutLength,''', '''  fMessenger->DeclareProperty("run16240FanoutUniformSpread",fRun16240FanoutUniformSpread,
      "Run 16240: square (H2) fibres spread transversely at the same rate as they separate in z (no delayed spread). "
      "With fanoutLinearFanout true every fibre runs straight from bend start to the SiPM. Default false = original.")
      .SetStates(G4State_PreInit);
  fMessenger->DeclarePropertyWithUnit("run16240FanoutLength","mm",fRun16240FanoutLength,''')
    # ---- H2 29-fibre navigator control: keep the far-end probe inside the (possibly shortened) far-end tail ----
    # Original probe u = -30 mm (local, far-end side). With fibreFarEndExtension 40 mm the tail reaches -54.5 mm, so the
    # probe is unchanged; a fibre shift toward the SiPM (extension 40-d) moves the far end to -14.5-(40-d) mm and the probe
    # follows to the middle of the tail. extension 0 (no tail) keeps -30 mm as in the original.
    s = replace_once(s, '''      for(G4double u:{0.*mm,-30.*mm}) {''', '''      const G4double farProbe=fFibreFarEndExtension>0.
          ? std::max(-30.*mm,GetActiveLongitudinalBounds(plane)[0]-.5*fFibreFarEndExtension) : -30.*mm;
      for(G4double u:{0.*mm,farProbe}) {''')
    # ---- World material (optional; false keeps the original G4_AIR world) ----
    s = replace_once(s, '''  auto* world = new G4LogicalVolume(worldSolid, air, "WorldLV");''', '''  // Run 16240: optional vacuum world (G4_Galactic). RINDEX 1.0 keeps optical photons
  // propagating in the world exactly as in air apart from n = 1.0003 -> 1.0.
  G4Material* worldMaterial = air;
  if(fRun16240WorldGalactic) {
    worldMaterial = G4NistManager::Instance()->FindOrBuildMaterial("G4_Galactic");
    if(!worldMaterial->GetMaterialPropertiesTable())
      AddConstantOptics(worldMaterial, 1.0, 100.*m);
  }
  G4cout << "RUN16240_WORLD_MATERIAL " << worldMaterial->GetName() << G4endl;
  auto* world = new G4LogicalVolume(worldSolid, worldMaterial, "WorldLV");''')
    s = replace_once(s, '''  fMessenger->DeclarePropertyWithUnit("run16240FanoutLength","mm",fRun16240FanoutLength,''', '''  fMessenger->DeclareProperty("run16240WorldGalactic",fRun16240WorldGalactic,
      "Run 16240: world volume material G4_Galactic instead of G4_AIR (default false = original).")
      .SetStates(G4State_PreInit);
  fMessenger->DeclarePropertyWithUnit("run16240FanoutLength","mm",fRun16240FanoutLength,''')
    s = replace_once(s, '''    G4int plane, G4int channel) const {
  const auto slot = ResolveLayoutSlot(
      GetPlaneLayout(plane), GetPlaneChannelOrder(plane), channel);
  return slot.columns == 32 ? slot.column/4 : slot.column/2;''','''    G4int plane, G4int channel) const {
  if(plane>=2&&plane<4&&!fH2PhysicalRound) {
    RequireRun16240SquareContract(plane);
    return run16240::kSquareDaqOfLocal[std::clamp(channel,0,31)]%8;
  }
  const auto slot = ResolveLayoutSlot(
      GetPlaneLayout(plane), GetPlaneChannelOrder(plane), channel);
  return slot.columns == 32 ? slot.column/4 : slot.column/2;''')
    save(dc, old, s)

    hh = root/'models/original/include/DetectorConstruction.hh'
    old = hh.read_text()
    s = replace_once(old, '  G4int GetPlaneFanoutRow(G4int plane, G4int channel) const;',
                     '  void RequireRun16240SquareContract(G4int plane) const;\n'
                     '  G4int GetPlaneFanoutRow(G4int plane, G4int channel) const;')
    s = replace_once(s, '  G4double fFibreFarEndExtension = 0.*mm;',
                     '  G4double fFibreFarEndExtension = 0.*mm;\n'
                     '  G4double fRun16240BendFromFarEndH1 = 0.*mm;\n'
                     '  G4double fRun16240BendFromFarEndH2 = 0.*mm;\n'
                     '  G4double fRun16240FanoutLength = 0.*mm;\n'
                     '  G4bool fRun16240WorldGalactic = false;\n'
                     '  G4bool fRun16240FanoutUniformSpread = false;')
    save(hh, old, s)

    # ---- ActionInitialization.cc: DAQ-keyed calibration and MID labels ----
    ai = root/'models/original/src/ActionInitialization.cc'
    old = ai.read_text()
    s = old
    assert s.count('constexpr std::array<G4int,4> mid{{1,9,15,13}};') == 2
    s = s.replace('constexpr std::array<G4int,4> mid{{1,9,15,13}};',
                  'constexpr std::array<G4int,4> mid{{3,13,5,7}};  // Run 16240')
    helpers = '''  // Run 16240: calibration files are keyed by (MID, 1-based DAQ channel).
  static G4int Run16240PlaneOfMid(G4int mid) {
    return mid==3?0:mid==13?1:mid==5?2:mid==7?3:-1;
  }
  G4int Run16240DaqOfLocal(G4int plane,G4int local) const {
    return fDetector->GetPlaneFanoutRow(plane,local)*8+
           fDetector->GetPlaneFanoutColumn(plane,local);
  }
  G4int Run16240GlobalOfDaq(G4int plane,G4int daq) const {
    G4int found=-1;
    for(G4int local=0;local<32;++local) {
      if(Run16240DaqOfLocal(plane,local)!=daq)continue;
      if(found>=0)
        G4Exception("OpticalEventAction::Run16240GlobalOfDaq","HODO_RUN16240_MAP",
                    FatalException,"DAQ channel maps to two local channels.");
      found=plane*32+local;
    }
    if(found<0)
      G4Exception("OpticalEventAction::Run16240GlobalOfDaq","HODO_RUN16240_MAP",
                  FatalException,"DAQ channel has no local channel.");
    return found;
  }
  void LoadNoise() {'''
    s = replace_once(s, '  void LoadNoise() {', helpers)
    s = replace_once(s, '''    std::ifstream input("channel_noise_summary.csv");
    if (!input)
      input.open("../reference/experimental/run15105/channel_noise_summary.csv");''',
                     '''    std::ifstream input("run16240_channel_noise.csv");''')
    s = replace_once(s, '''      const G4int plane=mid==1 ? 0 : mid==9 ? 1 : mid==15 ? 2 :
                        mid==13 ? 3 : -1;
      if (plane>=0 && channel>=1 && channel<=32 && rms>0.) {
        fNoiseRms[plane*32+channel-1]=rms;''', '''      const G4int plane=Run16240PlaneOfMid(mid);
      if (plane>=0 && channel>=1 && channel<=32 && rms>0.) {
        fNoiseRms[Run16240GlobalOfDaq(plane,channel-1)]=rms;''')
    s = replace_once(s, '(CONFIRMED MID1,9,15,13 -> H1X,H1Y,H2X,H2Y)',
                     '(Run16240 MID3,13,5,7 -> H1X,H1Y,H2X,H2Y; DAQ-channel keyed)')
    s = replace_once(s, '''    const std::array<std::string,2> filenames{
      "park_yewon_thresholds_mid1_mid9.csv",
      "park_yewon_thresholds_mid13_mid15.csv"
    };''', '''    const std::array<std::string,1> filenames{
      "run16240_thresholds.csv"
    };''')
    s = replace_once(s, '''      if(!input)input.open(("../reference/experimental/run15105/"+filename).c_str());
''', '')
    s = replace_once(s, '''        const G4int plane=mid==1?0:mid==9?1:mid==15?2:mid==13?3:-1;
        if(plane<0||channel<1||channel>32||threshold<=0.)continue;
        fParkThreshold[plane*32+channel-1]=threshold;''', '''        const G4int plane=Run16240PlaneOfMid(mid);
        if(plane<0||channel<1||channel>32||threshold<=0.)continue;
        fParkThreshold[Run16240GlobalOfDaq(plane,channel-1)]=threshold;''')
    s = replace_once(s, '''      for (G4int channel=0; channel<32; ++channel) {
        const auto gain = measured[mappedBoard-1][channel];
        if (gain > 0.) fGain[plane*32 + channel] = gain;
      }''', '''      for (G4int channel=0; channel<32; ++channel) {
        // Gain file rows are SiPM pixels (= DAQ channels); channel is local.
        const auto gain = measured[mappedBoard-1][Run16240DaqOfLocal(plane,channel)];
        if (gain > 0.) fGain[plane*32 + channel] = gain;
      }''')
    save(ai, old, s)

    shutil.copyfile(BASE/'tests/run16240_core_entry.cc', root/'run16240_core_entry.cc')
    (root/'CMakeLists.txt').write_text('''cmake_minimum_required(VERSION 3.16)
project(HodoscopeRun16240 LANGUAGES CXX)
find_package(Geant4 11.4.1 EXACT REQUIRED)
include(${Geant4_USE_FILE})
add_executable(hodoscope-run16240 models/original/src/main.cc models/original/src/DetectorConstruction.cc models/original/src/ActionInitialization.cc models/original/src/V21GeometryTolerance.cc)
target_include_directories(hodoscope-run16240 PRIVATE models/original/include)
target_compile_features(hodoscope-run16240 PRIVATE cxx_std_17)
target_link_libraries(hodoscope-run16240 PRIVATE ${Geant4_LIBRARIES})
include(CTest)
if(BUILD_TESTING)
  add_executable(run16240-core-entry-test run16240_core_entry.cc models/original/src/V21GeometryTolerance.cc)
  target_include_directories(run16240-core-entry-test PRIVATE models/original/include)
  target_compile_features(run16240-core-entry-test PRIVATE cxx_std_17)
  target_link_libraries(run16240-core-entry-test PRIVATE ${Geant4_LIBRARIES})
  add_test(NAME run16240_core_entry COMMAND run16240-core-entry-test)
endif()
''')
    (root/'run16240.patch').write_text(''.join(patch))
    channel_map = dict(
        planes={'H1X': dict(mid=3, fibre='round'), 'H1Y': dict(mid=13, fibre='round'),
                'H2X': dict(mid=5, fibre='square'), 'H2Y': dict(mid=7, fibre='square')},
        round_daq_of_local=[(2*(k//16)+(k % 16) % 2)*8 + (k % 16)//2 for k in range(32)],
        square_daq_of_local=sq, square_physical_locals=29,
        square_locals_moved_from_legacy=moved,
        note='local channel = fibre index (0-based); DAQ channel 0-based; MID3/13 X/Y assignment provisional. WARNING: planes{} are the Geant4 build labels and are WRONG for the data; real assignment (data MID3/13/5/7 <- sim plane 1/0/3/2, MID13 and MID7 mirrored) is code/simdata.py MAP, see OVERVIEW_KO.md')
    (root/'RUN16240_CHANNEL_MAP.json').write_text(json.dumps(channel_map, indent=2)+'\n')
    files = sorted(f for f in root.rglob('*') if f.is_file())
    (root/'SOURCE.json').write_text(json.dumps(dict(
        generator='scripts/build_run16240_source.py', sheet_sha256=SHEET_SHA256,
        files={str(f.relative_to(root)): hashlib.sha256(f.read_bytes()).hexdigest() for f in files}),
        indent=2)+'\n')
    print('RUN16240_SOURCE_READY', root, 'square locals moved:', moved)


if __name__ == '__main__':
    main()
