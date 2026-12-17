#include "enums.h"
#include "global.h"

#include "traits/metric.h"
#include "utils/error.h"

#include "framework/domain/mesh.h"
#include "framework/domain/metadomain.h"
#include "framework/specialization_registry.h"

#include <cmath>

namespace ntt {

  template <SimEngine::type S, MetricClass M>
  void Metadomain<S, M>::ShiftByCells(int n_cells, in dir) {
    static_assert(CartesianMetricClass<M>,
                  "ShiftByCells is only implemented for Cartesian metrics");
    raise::ErrorIf(
      n_cells == 0,
      "ShiftByCells called with n_cells = 0, no shift will be performed",
      HERE);

    // Every edge is placed a whole number of cells of the initial grid away
    // from where that grid started, in double precision, so it is rounded only
    // once. Adding n_cells * dx to the edges in real_t instead lets the
    // round-off build up: the box width, and the dx the metric recomputes from
    // it, drift until the metric's dx2 == dx1 check fails.
    const auto d    = static_cast<unsigned short>(dir);
    const auto x0   = static_cast<double>(g_extent0[d].first);
    const auto dx0  = (static_cast<double>(g_extent0[d].second) - x0) /
                      static_cast<double>(g_mesh.n_active(dir));
    const auto edge = [x0, dx0](long i) {
      return static_cast<real_t>(x0 + static_cast<double>(i) * dx0);
    };
    // cells the box has moved so far (a restart restores the moved extent)
    const auto shift = std::lround(
                         (static_cast<double>(g_mesh.extent(dir).first) - x0) / dx0) +
                       static_cast<long>(n_cells);

    {
      // update metadomain g_mesh
      auto new_extent = g_mesh.extent();
      new_extent[d] = { edge(shift),
                        edge(shift + static_cast<long>(g_mesh.n_active(dir))) };
      g_mesh.set_extent(new_extent);
    }

    // update individual subdomain meshes
    for (auto& subdomain : g_subdomains) {
      const auto i_min = shift + static_cast<long>(subdomain.offset_ncells()[d]);
      auto new_extent = subdomain.mesh.extent();
      new_extent[d] = { edge(i_min),
                        edge(i_min +
                             static_cast<long>(subdomain.mesh.n_active(dir))) };
      subdomain.mesh.set_extent(new_extent);
    }
  }

  // NOLINTBEGIN(bugprone-macro-parentheses)
#define METADOMAIN_SHIFT(S, M, D)                                              \
  template void Metadomain<S, M<D>>::ShiftByCells(int n_cells, in dir);

  NTT_FOREACH_CARTESIAN_SPECIALIZATION(METADOMAIN_SHIFT)
#undef METADOMAIN_SHIFT
  // NOLINTEND(bugprone-macro-parentheses)

} // namespace ntt
