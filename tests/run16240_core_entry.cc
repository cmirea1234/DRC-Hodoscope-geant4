// Local mesh segment and ray from the Run 16240 20 mm campaign, seed 261958522.
// Keep the actual facet winding, diagonal and aspect ratio of faces 9 through 16.
#include "H2CoreBoundaryTessellatedSolid.hh"
#include "V21GeometryTolerance.hh"
#include "G4TriangularFacet.hh"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

using Point = G4ThreeVector;

static void buildSegment(H2CoreBoundaryTessellatedSolid& core) {
  const std::array<Point, 4> a = {{
      {-16., -14.4695, -19.5305}, {-16., -13.5305, -19.5305},
      {-16., -13.5305, -20.4695}, {-16., -14.4695, -20.4695}}};
  const std::array<Point, 4> b = {{
      {-65.51431997424945, -14.46949999999999, -19.53050148292116},
      {-65.51431997424945, -13.53049999999999, -19.53050148292116},
      {-65.51668002575056, -13.53049999999999, -20.46949851707884},
      {-65.51668002575056, -14.46949999999999, -20.46949851707884}}};
  auto triangle = [&](const Point& x, const Point& y, const Point& z) {
    if (!core.AddFacet(new G4TriangularFacet(x, y, z, ABSOLUTE)))
      throw std::runtime_error("Invalid regression mesh");
  };
  for (int i = 0; i < 4; ++i) {
    const int j = (i+1) % 4;
    triangle(a[i], b[j], b[i]);
    triangle(a[i], a[j], b[j]);
  }
  triangle(a[0], a[2], a[1]);
  triangle(a[0], a[3], a[2]);
  triangle(b[0], b[1], b[2]);
  triangle(b[0], b[2], b[3]);
  core.SetSolidClosed(true);
}

int main() {
  hodoscope::v21::ConfigureGeometryToleranceBeforeGeometry();
  H2CoreBoundaryTessellatedSolid core("H2CoreEntryTest");
  buildSegment(core);
  const Point p(-47.22286317672275, -14.47335647415639, -19.51550096498042);
  const Point v(-0.3321928769411343, 0.2348524043069221, -0.9135054683475247);
  const auto tol = G4GeometryTolerance::GetInstance()->GetSurfaceTolerance();
  const auto expected = (-14.4695 - p.y())/v.y();
  const auto distance = core.DistanceToIn(p, v);
  if (!(std::abs(distance - expected) < 0.01*tol) ||
      core.Inside(p + distance*v) != kSurface ||
      core.Inside(p + (distance - 8*tol)*v) != kOutside ||
      core.Inside(p + (distance + 8*tol)*v) != kInside ||
      core.DistanceToIn(p, v) != distance) {
    std::cerr << "Expected entry via the side face at " << std::setprecision(17)
              << expected << " mm, got " << distance << " mm\n";
    return 1;
  }

  // Reflect the ray about the reported edge crossing. It now passes just
  // outside both faces, so accepting the extrapolated top plane is wrong.
  constexpr double reported = 0.01642023042751937;
  const Point away(v.x(), -v.y(), v.z());
  const auto miss = p + reported*(v-away);
  if (core.DistanceToIn(miss, away) != kInfinity) {
    std::cerr << "Near miss incorrectly entered the core\n";
    return 1;
  }
  // A regular crossing must retain Geant4's original distance exactly.
  const Point direct(-47., -14., -19.);
  const Point down(0., 0., -1.);
  const auto original = core.G4TessellatedSolid::DistanceToIn(direct, down);
  if (!(original > 0. && original < kInfinity) ||
      core.DistanceToIn(direct, down) != original ||
      core.Inside(direct + original*down) != kSurface) {
    std::cerr << "Ordinary top-face entry changed\n";
    return 1;
  }
  std::cout << "RUN16240_CORE_ENTRY_PASS\n";
}
