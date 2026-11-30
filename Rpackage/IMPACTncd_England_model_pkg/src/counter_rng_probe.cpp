/* IMPACTncdEngland is an implementation of the IMPACTncd framework, developed by Chris
 Kypridemos with contributions from Peter Crowther (Melandra Ltd), Maria
 Guzman-Castillo, Amandine Robert, and Piotr Bandosz.

 Copyright (C) 2018-2026 University of Liverpool, Chris Kypridemos

 IMPACTncdEngland is free software; you can redistribute it and/or modify it under
 the terms of the GNU General Public License as published by the Free Software
 Foundation; either version 3 of the License, or (at your option) any later
 version. This program is distributed in the hope that it will be useful, but
 WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
 FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more
 details. You should have received a copy of the GNU General Public License
 along with this program; if not, see <http://www.gnu.org/licenses/> or write
 to the Free Software Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston,
 MA 02110-1301 USA. */

// =============================================================================
// TEST PROBES FOR THE COUNTER-BASED SEEDING (src/counter_rng.h)
// -----------------------------------------------------------------------------
// The disease engine's draws (IMPACTncd_sim.cpp: rn1, the spell-length,
// diagnosis and mortality draws, and the competing-cause rn2) are consumed
// inside simcpp() / simcpp_year_based() and never returned to R. These probes
// reproduce them EXACTLY -- same generator type (dqrng pcg64), same seeding
// (ckrng::seed_counter()), same distribution object (dqrng::uniform_distribution
// on [0, 1)) -- so that inst/tinytest/test_counter_rng.R can measure them.
//
// The probes pin the ARITHMETIC; the source guard in test_counter_rng.R
// (section 7) pins the WIRING, i.e. that every engine call site goes through
// ckrng::seed_counter(). Neither alone is sufficient.
//
// Each probe builds its OWN local generator, so calling one never touches the
// engine's global generator or R's RNG state. The generator's initial seed is
// irrelevant: random_64bit_wrapper<pcg64>::seed(seed, stream) rebuilds the
// engine as pcg64(seed, stream) -- the increment c = 2*stream + 1 first, then
// the state (seed + c)*a + c from both -- so the draws that follow depend
// only on (seed, stream) -- which is what the golden values in the test
// (taken from IMPACTncd_Engl2026's probe, whose generator was seeded
// differently) confirm.
// =============================================================================

// [[Rcpp::depends(dqrng, BH, sitmo)]]

#include <mystdint.h>
#include <dqrng_generator.h>
#include <dqrng_distribution.h>
#include <pcg_random.hpp>
#include <Rcpp.h>
#include "counter_rng.h"

using namespace Rcpp;

namespace {

// A fresh pcg64 generator, of the type the engine uses. Local to each probe
// call; its seed is overwritten by every seed_counter() call below.
inline dqrng::rng64_t probe_generator()
{
  return dqrng::generator<pcg64>(uint64_t(20261129));
}

// Throw a clear R error if pid and year differ in length.
inline void check_same_length(const IntegerVector& pid,
                              const IntegerVector& year)
{
  if (year.size() != pid.size())
    stop("pid and year must have the same length.");
}

} // namespace

//' Probe the counter-based addressing: first draw (testing only)
//'
//' Returns one U(0, 1) per element of \code{pid}/\code{year} for an arbitrary
//' \code{(domain, a, b, c)} identity, using the same
//' \code{ckrng::person_year()} / \code{ckrng::draw_id()} /
//' \code{ckrng::seed_counter()} path as the disease engine. Same signature and
//' semantics as \code{counter_rng_probe()} in IMPACTncd_Engl2026, so the two
//' can be compared value for value.
//'
//' The engine uses the two-argument \code{draw_id()}; pass \code{c = 0} to
//' reproduce it (the four-argument form with \code{c = 0} is exactly the
//' two-argument one). The engine's incidence draw \code{rn1} for disease
//' \code{d} at Monte Carlo iteration \code{mc} is
//' \code{counter_rng_probe(pid, year, 1L, mc, d_seed, 0L)}, and its
//' competing-cause draw \code{rn2} is
//' \code{counter_rng_probe(pid, year, 2L, mc, 1L, 0L)}.
//'
//' @param pid,year Integer vectors of the same length.
//' @param domain One of the \code{ckrng::DOM_*} constants of
//'   \code{src/counter_rng.h}: 1 = disease engine (\code{DOM_DISEASE}),
//'   2 = competing-cause draw (\code{DOM_DEATH}); 3-8 are reserved.
//' @param a,b,c The consumer's own identifiers, e.g. \code{(mc, disease seed,
//'   0)} for the engine.
//' @return Numeric vector of uniforms on [0, 1), same length as \code{pid}.
//' @keywords internal
// [[Rcpp::export(rng = false)]]
NumericVector counter_rng_probe(const IntegerVector& pid,
                                const IntegerVector& year,
                                const int domain, const int a, const int b,
                                const int c)
{
  check_same_length(pid, year);
  const R_xlen_t n = pid.size();
  const uint64_t id = ckrng::draw_id(static_cast<uint64_t>(domain), a, b, c);
  dqrng::rng64_t g = probe_generator();
  dqrng::uniform_distribution uniform{};
  NumericVector out(n);
  for (R_xlen_t i = 0; i < n; ++i) {
    ckrng::seed_counter(g, ckrng::person_year(pid[i], year[i]), id);
    out[i] = uniform(*g);
  }
  return out;
}


//' Probe the counter-based addressing: a sequence of draws (testing only)
//'
//' For each element of \code{pid}/\code{year}, seeds ONCE with
//' \code{ckrng::seed_counter(g, person_year(pid, year), draw_id(domain, a, b))}
//' -- the two-argument \code{draw_id()}, as the engine uses -- and returns the
//' first \code{k} uniforms drawn from that seeding. Column \code{j} is the
//' \code{j}-th draw, i.e. draw POSITION \code{j}.
//'
//' This mirrors the engine, which takes several draws in sequence from one
//' \code{DOM_DISEASE} seeding per (pid, year, disease): position 1 is the
//' incidence draw \code{rn1}; then, only on an onset or prevalent-entry row of a
//' stochastically cured disease, the spell length; then the diagnosis draw;
//' then the mortality draw. Column 1 equals
//' \code{counter_rng_probe(pid, year, domain, a, b, 0L)}.
//'
//' @param pid,year Integer vectors of the same length.
//' @param domain One of the \code{ckrng::DOM_*} constants (see
//'   \code{counter_rng_probe()}).
//' @param a,b The consumer's own identifiers, e.g. \code{(mc, disease seed)}.
//' @param k Number of draws per seeding, at least 1.
//' @return Numeric matrix with \code{length(pid)} rows and \code{k} columns.
//' @keywords internal
// [[Rcpp::export(rng = false)]]
NumericMatrix counter_rng_probe_seq(const IntegerVector& pid,
                                    const IntegerVector& year,
                                    const int domain, const int a,
                                    const int b, const int k)
{
  check_same_length(pid, year);
  if (k < 1) stop("k must be at least 1.");
  const R_xlen_t n = pid.size();
  const uint64_t id = ckrng::draw_id(static_cast<uint64_t>(domain), a, b);
  dqrng::rng64_t g = probe_generator();
  dqrng::uniform_distribution uniform{};
  NumericMatrix out(n, k);
  for (R_xlen_t i = 0; i < n; ++i) {
    ckrng::seed_counter(g, ckrng::person_year(pid[i], year[i]), id);
    for (int j = 0; j < k; ++j) out(i, j) = uniform(*g);
  }
  return out;
}


//' Probe the PRE-FIX addressing (testing only)
//'
//' Reproduces exactly what \code{simcpp()} and \code{simcpp_year_based()} did
//' before the fix: the draw's identity passed as pcg64's STREAM
//' (\code{u32tou64(a, b)}, with \code{a = mc} and \code{b} the disease seed, or
//' 1 for the competing-cause draw), with the state held at \code{(pid, year)}.
//' Returns the first draw of that seeding. Retained so that
//' \code{test_counter_rng.R} can show that its thresholds FIRE: between adjacent
//' \code{b} the spurious correlation is about +0.03, and between this model's
//' hashed disease seeds it reaches about 0.11.
//'
//' This is the sole caller of \code{ckrng::seed_counter_legacy()}; the test's
//' source guard checks that.
//'
//' @param pid,year Integer vectors of the same length.
//' @param a,b The identity, as \code{u32tou64(a, b)} -- the old stream.
//' @return Numeric vector of uniforms on [0, 1), same length as \code{pid}.
//' @keywords internal
// [[Rcpp::export(rng = false)]]
NumericVector counter_rng_probe_legacy(const IntegerVector& pid,
                                       const IntegerVector& year,
                                       const int a, const int b)
{
  check_same_length(pid, year);
  const R_xlen_t n = pid.size();
  const uint64_t id = ckrng::u32tou64(static_cast<unsigned int>(a),
                                      static_cast<unsigned int>(b));
  dqrng::rng64_t g = probe_generator();
  dqrng::uniform_distribution uniform{};
  NumericVector out(n);
  for (R_xlen_t i = 0; i < n; ++i) {
    ckrng::seed_counter_legacy(g, ckrng::person_year(pid[i], year[i]), id);
    out[i] = uniform(*g);
  }
  return out;
}
