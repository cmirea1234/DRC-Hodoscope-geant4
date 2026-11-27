"""Reduce one CBDsim ROOT file to per-event T1/T2 energy deposit, detected photons and photon-arrival histograms."""
import sys
import numpy as np
import ROOT

root_file, lib, out = sys.argv[1:4]
ROOT.gROOT.SetBatch(True)
if ROOT.gSystem.Load(lib) < 0:
    raise RuntimeError('cannot load rootIO dictionary')
f = ROOT.TFile.Open(root_file)
t = f.Get('CBDsim')
edep, det, vtx, bins = [], [], [], []
for i in range(t.GetEntries()):
    t.GetEntry(i)
    ev = t.CBDsimEventData
    e = [0., 0.]
    for d in ev.Edeps:
        e[int(d.triggerNum)] += float(d.Edep)
    edep.append(e)
    det.append([int(ev.siPMPhotonSumTrig0), int(ev.siPMPhotonSumTrig1)])
    vtx.append([ev.primaryVx, ev.primaryVy])
    h = []
    for trig in (0, 1):
        c = getattr(ev, f'timeMergedCountsTrig{trig}')
        lo = getattr(ev, f'timeMergedEdgeLowTrig{trig}')
        hi = getattr(ev, f'timeMergedEdgeHighTrig{trig}')
        h.append(np.array([[lo[j], hi[j], c[j]] for j in range(len(c)) if c[j]], float).reshape(-1, 3))
    bins.append(h)
np.savez_compressed(out, edep_mev=np.array(edep), detected=np.array(det), vertex_mm=np.array(vtx),
                    bins_t1=np.array([b[0] for b in bins], dtype=object),
                    bins_t2=np.array([b[1] for b in bins], dtype=object))
print('events', len(edep))
