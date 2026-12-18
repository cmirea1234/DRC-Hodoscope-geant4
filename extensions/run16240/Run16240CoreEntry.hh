#pragma once

#include "G4Exception.hh"
#include "G4GeometryTolerance.hh"
#include "G4TessellatedSolid.hh"
#include "G4VFacet.hh"
#include "G4ios.hh"
#include <iomanip>
#include <sstream>

namespace run16240 {

// On long, narrow triangles the facet intersection test can accept a point
// beyond an edge that the solid's own Inside() classifies as outside.
// Only for that inconsistency, recheck the unchanged mesh in length units.
inline G4double coreEntry(const G4TessellatedSolid& solid,
                          const G4ThreeVector& p, const G4ThreeVector& v,
                          G4double proposed) {
  if (!(proposed > 0. && proposed < kInfinity) ||
      solid.Inside(p + proposed*v) != kOutside) return proposed;

  const auto halfTol = 0.5*G4GeometryTolerance::GetInstance()->GetSurfaceTolerance();
  G4double first = kInfinity;
  for (G4int i = 0; i < solid.GetNumberOfFacets(); ++i) {
    const auto* face = solid.GetFacet(i);
    const auto normal = face->GetSurfaceNormal();
    const auto slope = normal.dot(v);
    if (slope >= 0.) continue;  // Entry through an outward-oriented face.
    const auto distance = normal.dot(face->GetVertex(0) - p)/slope;
    if (!(distance > 0. && distance < first)) continue;

    const auto q = p + distance*v;
    const auto count = face->GetNumberOfVertices();
    bool onFace = true;
    for (G4int j = 0; j < count; ++j) {
      const auto a = face->GetVertex(j);
      const auto edge = face->GetVertex((j + 1) % count) - a;
      // Signed perpendicular distance to the edge, scaled by its length.
      if (normal.dot(edge.cross(q - a)) < -halfTol*edge.mag()) {
        onFace = false;
        break;
      }
    }
    if (onFace) first = distance;
  }

  // A true miss has no incoming face. Never advance a track past an
  // unresolved crossing or turn a contradictory finite entry into a miss.
  if (first < kInfinity && solid.Inside(p + first*v) != kSurface) {
    G4ExceptionDescription error;
    error << "solid=" << solid.GetName() << " p=" << p << " v=" << v
          << " original=" << proposed << " recomputed=" << first;
    G4Exception("run16240::coreEntry", "HODO_CORE_ENTRY_UNRESOLVED",
                FatalException, error);
  }
  std::ostringstream audit;
  audit << std::setprecision(17) << "RUN16240_CORE_ENTRY solid=" << solid.GetName()
        << " original_mm=" << proposed << " corrected_mm=" << first;
  G4cout << audit.str() << G4endl;
  return first;
}

}  // namespace run16240
