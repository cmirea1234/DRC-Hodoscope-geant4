"""Generate the beam-test build: the Run 16240 build source plus a Gaussian beam generator.

Steps:
  1. scripts/build_run16240_source.py --output <out> (unchanged Run 16240 source).
  2. Add a beam-test primary generator (default off, so the Run 16240 behaviour is unchanged):
       /hodo/beamTestMode true
       /hodo/beamParticle e-
       /hodo/beamEnergy 3 GeV
       /hodo/beamMeanX 0 mm      /hodo/beamMeanY 0 mm
       /hodo/beamSigmaX 3.7 mm   /hodo/beamSigmaY 3.8 mm
       /hodo/beamSourceZ 110 mm
     Each event: one particle at (N(meanX,sigmaX), N(meanY,sigmaY), sourceZ), direction (0,0,-1),
     i.e. a parallel beam along -z (no angular divergence).  Requires /hodo/cosmicBeam false.
       /hodo/beamProfileFile <path>   (optional) measured beam profile: text file of 'x_mm y_mm' rows
     ('#' comments).  When set, each event takes a uniformly random row (plus beamMeanX/Y) instead of
     the Gaussian; beamSigmaX/Y must then be 0.
       /hodo/beamExitScoring true    (optional, default off) record every non-optical particle that
       /hodo/beamExitZ -30 mm         crosses z = beamExitZ downward (after H2) in the 'beam_exit' ntuple:
     event, track, parent, pdg, kinetic energy, x, y, direction, time at the plane.
  3. Binary name hodoscope-beamtest.
"""
import argparse
import difflib
import hashlib
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def replace_once(text, old, new):
    assert text.count(old) == 1, f'patch anchor not unique ({text.count(old)}): {old[:80]!r}'
    return text.replace(old, new)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    root = a.output.resolve()
    subprocess.run([sys.executable, str(HERE/'build_run16240_source.py'), '--output', str(root)], check=True)
    patch = []

    def save(path, old, new):
        path.write_text(new)
        patch.extend(difflib.unified_diff(old.splitlines(True), new.splitlines(True),
                     fromfile=str(path.relative_to(root)), tofile=str(path.relative_to(root))))

    # ---- DetectorConstruction.hh: beam parameters ----
    hh = root/'models/original/include/DetectorConstruction.hh'
    old = hh.read_text()
    s = replace_once(old, '#include <map>', '#include <map>\n#include <vector>')
    s = replace_once(s, '  G4bool GetCosmicBeam() const { return fCosmicBeam; }',
                     '''  G4bool GetCosmicBeam() const { return fCosmicBeam; }
  // Beam test (scripts/build_beamtest_source.py)
  G4bool GetBeamTestMode() const { return fBeamTestMode; }
  const G4String& GetBeamParticle() const { return fBeamParticle; }
  G4double GetBeamEnergy() const { return fBeamEnergy; }
  G4double GetBeamMeanX() const { return fBeamMeanX; }
  G4double GetBeamMeanY() const { return fBeamMeanY; }
  G4double GetBeamSigmaX() const { return fBeamSigmaX; }
  G4double GetBeamSigmaY() const { return fBeamSigmaY; }
  G4double GetBeamSourceZ() const { return fBeamSourceZ; }
  const std::vector<G4double>& GetBeamProfileX() const { return fBeamProfileX; }
  const std::vector<G4double>& GetBeamProfileY() const { return fBeamProfileY; }
  G4bool GetBeamExitScoring() const { return fBeamExitScoring; }
  G4double GetBeamExitZ() const { return fBeamExitZ; }''')
    s = replace_once(s, '  G4bool fCosmicBeam = false;',
                     '''  G4bool fCosmicBeam = false;
  G4bool fBeamTestMode = false;
  G4String fBeamParticle = "e-";
  G4double fBeamEnergy = 3.*GeV;
  G4double fBeamMeanX = 0.*mm;
  G4double fBeamMeanY = 0.*mm;
  G4double fBeamSigmaX = 0.*mm;
  G4double fBeamSigmaY = 0.*mm;
  G4double fBeamSourceZ = 110.*mm;
  G4String fBeamProfileFile = "";
  std::vector<G4double> fBeamProfileX, fBeamProfileY;
  G4bool fBeamExitScoring = false;
  G4double fBeamExitZ = -30.*mm;''')
    save(hh, old, s)

    # ---- DetectorConstruction.cc: messenger commands + validation ----
    dc = root/'models/original/src/DetectorConstruction.cc'
    old = dc.read_text()
    s = replace_once(old, '''  fMessenger->DeclarePropertyWithUnit("run16240FanoutLength","mm",fRun16240FanoutLength,''', '''  fMessenger->DeclareProperty("beamTestMode",fBeamTestMode,
      "Beam test: parallel Gaussian beam along -z instead of cosmic muons (needs cosmicBeam false).")
      .SetStates(G4State_PreInit);
  fMessenger->DeclareProperty("beamParticle",fBeamParticle,"Beam test: particle name (e.g. e-).")
      .SetStates(G4State_PreInit);
  fMessenger->DeclarePropertyWithUnit("beamEnergy","GeV",fBeamEnergy,"Beam test: kinetic energy.")
      .SetStates(G4State_PreInit);
  fMessenger->DeclarePropertyWithUnit("beamMeanX","mm",fBeamMeanX,"Beam test: Gaussian mean in x.")
      .SetStates(G4State_PreInit);
  fMessenger->DeclarePropertyWithUnit("beamMeanY","mm",fBeamMeanY,"Beam test: Gaussian mean in y.")
      .SetStates(G4State_PreInit);
  fMessenger->DeclarePropertyWithUnit("beamSigmaX","mm",fBeamSigmaX,"Beam test: Gaussian sigma in x (0 = pencil).")
      .SetStates(G4State_PreInit);
  fMessenger->DeclarePropertyWithUnit("beamSigmaY","mm",fBeamSigmaY,"Beam test: Gaussian sigma in y (0 = pencil).")
      .SetStates(G4State_PreInit);
  fMessenger->DeclarePropertyWithUnit("beamSourceZ","mm",fBeamSourceZ,"Beam test: z of the generation plane.")
      .SetStates(G4State_PreInit);
  fMessenger->DeclareProperty("beamProfileFile",fBeamProfileFile,
      "Beam test: text file of measured 'x_mm y_mm' rows; each event samples one row (sigma must be 0).")
      .SetStates(G4State_PreInit);
  fMessenger->DeclareProperty("beamExitScoring",fBeamExitScoring,
      "Beam test: record particles crossing z = beamExitZ downward in the beam_exit ntuple.")
      .SetStates(G4State_PreInit);
  fMessenger->DeclarePropertyWithUnit("beamExitZ","mm",fBeamExitZ,"Beam test: z of the exit scoring plane.")
      .SetStates(G4State_PreInit);
  fMessenger->DeclarePropertyWithUnit("run16240FanoutLength","mm",fRun16240FanoutLength,''')
    s = replace_once(s, '''  auto* worldSolid = new G4Box("World", worldXY, worldXY, worldZ);''', '''  if(fBeamTestMode) {
    const G4double frontZ=std::max(fTriggerZ[0],fTriggerZ[1])+.5*fTriggerThickness;
    if(fCosmicBeam||fUseBuilding||!(fBeamEnergy>0.)||!(fBeamSigmaX>=0.)||!(fBeamSigmaY>=0.)||
       !(fBeamSourceZ>frontZ)||!(fBeamSourceZ<worldZ)||std::abs(fBeamMeanX)>=worldXY||
       std::abs(fBeamMeanY)>=worldXY)
      G4Exception("DetectorConstruction::Construct","HODO_BEAMTEST",FatalException,
                  "beamTestMode needs cosmicBeam false, no building, energy>0, sigma>=0 and "
                  "trigger front < beamSourceZ < world half z.");
    fBeamProfileX.clear(); fBeamProfileY.clear();
    if(!fBeamProfileFile.empty()) {
      std::ifstream in(fBeamProfileFile);
      std::string line;
      while(in && std::getline(in,line)) {
        if(line.empty()||line[0]=='#') continue;
        std::istringstream ss(line); G4double x=0., y=0.;
        if(!(ss>>x>>y)||!std::isfinite(x)||!std::isfinite(y))
          G4Exception("DetectorConstruction::Construct","HODO_BEAMTEST_PROFILE",FatalException,
                      "beamProfileFile: unreadable row.");
        fBeamProfileX.push_back(x*mm); fBeamProfileY.push_back(y*mm);
      }
      if(fBeamProfileX.size()<100||fBeamSigmaX!=0.||fBeamSigmaY!=0.)
        G4Exception("DetectorConstruction::Construct","HODO_BEAMTEST_PROFILE",FatalException,
                    "beamProfileFile needs >= 100 rows and beamSigmaX = beamSigmaY = 0.");
      G4cout<<"BEAMTEST_PROFILE file="<<fBeamProfileFile<<" rows="<<fBeamProfileX.size()<<G4endl;
    }
    G4cout<<"BEAMTEST_BEAM particle="<<fBeamParticle<<" energy_gev="<<fBeamEnergy/GeV
          <<" mean_x_mm="<<fBeamMeanX/mm<<" mean_y_mm="<<fBeamMeanY/mm
          <<" sigma_x_mm="<<fBeamSigmaX/mm<<" sigma_y_mm="<<fBeamSigmaY/mm
          <<" source_z_mm="<<fBeamSourceZ/mm<<G4endl;
    G4cout<<"BEAMTEST_LAYOUT trigger1_z_mm="<<fTriggerZ[0]/mm<<" trigger2_z_mm="<<fTriggerZ[1]/mm
          <<" h1_z_mm="<<fHodoscopeFanoutZ[0]/mm<<" h2_z_mm="<<fHodoscopeFanoutZ[1]/mm<<G4endl;
    if(fBeamExitScoring) {
      if(!(fBeamExitZ<fHodoscopeFanoutZ[1]-3.*mm)||!(fBeamExitZ>-worldZ))
        G4Exception("DetectorConstruction::Construct","HODO_BEAMTEST_EXIT",FatalException,
                    "beamExitZ must lie between the world floor and 3 mm below the H2 centre.");
      G4cout<<"BEAMTEST_EXIT z_mm="<<fBeamExitZ/mm<<G4endl;
    }
  }
  auto* worldSolid = new G4Box("World", worldXY, worldXY, worldZ);''')
    save(dc, old, s)

    # ---- ActionInitialization.cc: Gaussian beam branch in the primary generator ----
    ai = root/'models/original/src/ActionInitialization.cc'
    old = ai.read_text()
    s = replace_once(old, '''    } else if (fDetector->GetCosmicBeam()) {''', '''    } else if (fDetector->GetBeamTestMode()) {
      // Beam test: parallel Gaussian beam along -z (Geant4 engine, /random/setSeeds).
      if(!fBeamParticleSet) {
        auto* particle=G4ParticleTable::GetParticleTable()->FindParticle(fDetector->GetBeamParticle());
        if(!particle)
          G4Exception("PrimaryGenerator::GeneratePrimaries","HODO_BEAMTEST_PARTICLE",
                      FatalException,"Unknown /hodo/beamParticle.");
        fGun.SetParticleDefinition(particle);
        fGun.SetParticleEnergy(fDetector->GetBeamEnergy());
        fGun.SetParticleMomentumDirection({0.,0.,-1.});
        fBeamParticleSet=true;
      }
      const G4double sx=fDetector->GetBeamSigmaX(), sy=fDetector->GetBeamSigmaY();
      G4double x=fDetector->GetBeamMeanX()+(sx>0.?G4RandGauss::shoot(0.,sx):0.);
      G4double y=fDetector->GetBeamMeanY()+(sy>0.?G4RandGauss::shoot(0.,sy):0.);
      const auto& px=fDetector->GetBeamProfileX();
      if(!px.empty()) {   // measured profile: one uniformly random row per event
        const std::size_t i=std::min(px.size()-1,static_cast<std::size_t>(G4UniformRand()*px.size()));
        x+=px[i]; y+=fDetector->GetBeamProfileY()[i];
      }
      fGun.SetParticlePosition({x,y,fDetector->GetBeamSourceZ()});
    } else if (fDetector->GetCosmicBeam()) {''')
    s = replace_once(s, '''  G4ParticleGun fGun{1};''', '''  G4ParticleGun fGun{1};
  G4bool fBeamParticleSet=false;''')
    s = replace_once(s, '#include "G4UserSteppingAction.hh"',
                     '#include "G4UserSteppingAction.hh"\n#include "G4EventManager.hh"\n'
                     '// Beam test exit plane (scripts/build_beamtest_source.py): same id on every thread.\n'
                     'static G4int gBeamExitNtupleId = -1;')
    s = replace_once(s, '''    G4String rootName = fDetector->GetDiagnosticRootFile();''', '''    if(fDetector->GetBeamExitScoring()) {
      gBeamExitNtupleId=analysis->CreateNtuple("beam_exit","non-optical particles crossing the exit plane downward");
      analysis->CreateNtupleIColumn("event");
      analysis->CreateNtupleIColumn("track");
      analysis->CreateNtupleIColumn("parent");
      analysis->CreateNtupleIColumn("pdg");
      analysis->CreateNtupleDColumn("ekin_mev");
      analysis->CreateNtupleDColumn("x_mm");
      analysis->CreateNtupleDColumn("y_mm");
      analysis->CreateNtupleDColumn("dir_x");
      analysis->CreateNtupleDColumn("dir_y");
      analysis->CreateNtupleDColumn("dir_z");
      analysis->CreateNtupleDColumn("time_ns");
      analysis->FinishNtuple();
    }
    G4String rootName = fDetector->GetDiagnosticRootFile();''')
    s = replace_once(s, '''  void UserSteppingAction(const G4Step* step) override {
    const auto* track = step->GetTrack();
    if (track->GetDefinition() != G4OpticalPhoton::OpticalPhotonDefinition()) {''', '''  void UserSteppingAction(const G4Step* step) override {
    const auto* track = step->GetTrack();
    if (gBeamExitNtupleId>=0 && fEvent->Detector()->GetBeamExitScoring() &&
        track->GetDefinition() != G4OpticalPhoton::OpticalPhotonDefinition()) {
      // Beam test exit plane: downward crossing of z = beamExitZ (passive, before any return).
      const auto* pre=step->GetPreStepPoint(); const auto* post=step->GetPostStepPoint();
      const G4double z0=fEvent->Detector()->GetBeamExitZ();
      const G4ThreeVector a=pre->GetPosition(), b=post->GetPosition();
      if(a.z()>z0 && b.z()<=z0) {
        const G4double t=(a.z()-z0)/(a.z()-b.z());
        const G4ThreeVector x=a+t*(b-a), d=pre->GetMomentumDirection();
        auto* analysis=G4AnalysisManager::Instance();
        const auto* ev=G4EventManager::GetEventManager()->GetConstCurrentEvent();
        analysis->FillNtupleIColumn(gBeamExitNtupleId,0,ev?ev->GetEventID():-1);
        analysis->FillNtupleIColumn(gBeamExitNtupleId,1,track->GetTrackID());
        analysis->FillNtupleIColumn(gBeamExitNtupleId,2,track->GetParentID());
        analysis->FillNtupleIColumn(gBeamExitNtupleId,3,track->GetDefinition()->GetPDGEncoding());
        analysis->FillNtupleDColumn(gBeamExitNtupleId,4,(pre->GetKineticEnergy()+t*(post->GetKineticEnergy()-pre->GetKineticEnergy()))/MeV);
        analysis->FillNtupleDColumn(gBeamExitNtupleId,5,x.x()/mm);
        analysis->FillNtupleDColumn(gBeamExitNtupleId,6,x.y()/mm);
        analysis->FillNtupleDColumn(gBeamExitNtupleId,7,d.x());
        analysis->FillNtupleDColumn(gBeamExitNtupleId,8,d.y());
        analysis->FillNtupleDColumn(gBeamExitNtupleId,9,d.z());
        analysis->FillNtupleDColumn(gBeamExitNtupleId,10,(pre->GetGlobalTime()+t*(post->GetGlobalTime()-pre->GetGlobalTime()))/ns);
        analysis->AddNtupleRow(gBeamExitNtupleId);
      }
    }
    if (track->GetDefinition() != G4OpticalPhoton::OpticalPhotonDefinition()) {''')
    save(ai, old, s)

    cm = root/'CMakeLists.txt'
    old = cm.read_text()
    save(cm, old, old.replace('hodoscope-run16240', 'hodoscope-beamtest').replace('HodoscopeRun16240', 'HodoscopeBeamTest'))
    (root/'beamtest.patch').write_text(''.join(patch))
    files = sorted(f for f in root.rglob('*') if f.is_file() and f.name != 'SOURCE.json')
    (root/'SOURCE.json').write_text(json.dumps(dict(
        generator='scripts/build_beamtest_source.py (on top of build_run16240_source.py)',
        files={str(f.relative_to(root)): hashlib.sha256(f.read_bytes()).hexdigest() for f in files}),
        indent=2)+'\n')
    print('BEAMTEST_SOURCE_READY', root)


if __name__ == '__main__':
    main()
