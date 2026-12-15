#include <precice/Participant.hpp>

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

using Point = std::array<double, 3>;

void checkMesh(precice::Participant &probe, const std::string &mesh, const std::vector<Point> &expected)
{
  const auto count = probe.getMeshVertexSize(mesh);
  if (count != static_cast<int>(expected.size())) {
    throw std::runtime_error(mesh + " point count: expected " + std::to_string(expected.size()) +
                             ", received " + std::to_string(count));
  }

  std::vector<precice::VertexID> ids(count);
  std::vector<double> coordinates(3 * count);
  probe.getMeshVertexIDsAndCoordinates(mesh, ids, coordinates);

  // The receiving participant may see the points in a different order.
  for (const auto &point : expected) {
    bool found = false;
    for (int i = 0; i < count; ++i) {
      if (std::hypot(coordinates[3 * i] - point[0],
                     coordinates[3 * i + 1] - point[1],
                     coordinates[3 * i + 2] - point[2]) <= 1e-12) {
        found = true;
        break;
      }
    }
    if (!found) {
      throw std::runtime_error(mesh + " is missing an expected integration point");
    }
  }
}

int main()
{
  precice::Participant probe("Probe", "precice-config.xml", 0, 1);
  const std::array<double, 6> region{-5., 13., -1., 3., -1., 4.};
  for (const auto mesh : {"Solid-Nodes", "Tets", "Hexes"}) {
    probe.setMeshAccessRegion(mesh, region);
  }
  probe.initialize();

  checkMesh(probe, "Tets", {{11., 1., 0.125}});

  const double a = 1. / std::sqrt(3.);
  std::vector<Point> hexes;
  for (double x : {-a, a}) {
    for (double y : {-a, a}) {
      for (double z : {-a, a}) {
        hexes.push_back({x - 3., y + 1., z + 1.});
      }
    }
  }
  checkMesh(probe, "Hexes", hexes);

  std::array<precice::VertexID, 1> node;
  std::array<double, 3> coordinates;
  std::array<double, 3> displacement;
  const double dt = probe.getMaxTimeStepSize();
  probe.getMeshVertexIDsAndCoordinates("Solid-Nodes", node, coordinates);
  probe.readData("Solid-Nodes", "Displacement", node, dt, displacement);
  if (!std::isfinite(displacement[2]) || displacement[2] >= 0.0) {
    throw std::runtime_error("Expected a negative Z displacement at the loaded node");
  }
  probe.advance(dt);

  if (probe.isCouplingOngoing()) {
    throw std::runtime_error("Expected one completed coupling window");
  }
  probe.finalize();
}
